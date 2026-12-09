"""
OrCA-seq amplicon processing workflow for local MacBook Pro M3 execution
Covers: barbell -> amplicon_sorter -> primer_removal -> pybarrnap/COI reorganization
"""
# ----------------------------------------
# Setup
# ----------------------------------------
import os
import re
from pathlib import Path
configfile: "config.yaml"
# ----------------------------------------
# Configuration
# ----------------------------------------
RAW_READS = config.get("raw_reads", "raw_reads")
WORK_DIR = config.get("work_dir", "results")
os.makedirs(WORK_DIR, exist_ok=True)
# ----------------------------------------
# Helper: raw FASTQ path for a sample (single source of truth)
# ----------------------------------------
def sample_fastq_path(sample):
    """Return the raw FASTQ path for a sample (does not check existence)."""
    return Path(RAW_READS) / f"{sample}.fastq.gz"
# ----------------------------------------
# Discover samples
# ----------------------------------------
raw_dir = Path(RAW_READS)
if not raw_dir.exists():
    raise ValueError(f"Raw reads directory does not exist: {RAW_READS}")
SAMPLES = sorted(
    {
        path.name.removesuffix(".fastq.gz")
        for path in raw_dir.iterdir()
        if path.is_file() and path.name.endswith(".fastq.gz")
    }
)
if not SAMPLES:
    raise ValueError(
        f"No FASTQ files found in {RAW_READS}. Does it have the `fastq.gz` suffix?"
    )
print("Detected samples:")
for sample in SAMPLES:
    print(f"  {sample}")
# ----------------------------------------
# Wildcard constraints
# ----------------------------------------
wildcard_constraints:
    sample = "|".join(
        re.escape(s)
        for s in SAMPLES
    ),
    combo = r"[^/]+",
    amplicon_type = r"COIs|rRNAs"
# ----------------------------------------
# Parameters: defaults set in case config.yaml is missing them
# ----------------------------------------
PARAM_DEFAULTS = {
    "sp5_adapters": "adapters_primers/M13_amplicon_indices_forward.fa",
    "sp27_adapters": "adapters_primers/M13_amplicon_indices_reverse_valid.fa",
    "barbell_make_filters": "scripts/auxiliary_code/make_filters.py",
    "barbell_n_patterns": 200,
    "barbell_threads": 12,
    "amplicon_sorter_threads": 4,
    "primer_removal_threads": 1,
    "pybarrnap_threads": 1,
}

SP5_ADAPTERS = config.get("sp5_adapters", PARAM_DEFAULTS["sp5_adapters"])
SP27_ADAPTERS = config.get("sp27_adapters", PARAM_DEFAULTS["sp27_adapters"])

BARBELL_MAKE_FILTERS = config.get("barbell_make_filters", PARAM_DEFAULTS["barbell_make_filters"])
BARBELL_BIN = str(Path(config.get("barbell_bin", "~/barbell_native/bin/barbell")).expanduser())
if not os.access(BARBELL_BIN, os.X_OK):
    raise FileNotFoundError(f"barbell binary not found or not executable: {BARBELL_BIN}")
BARBELL_N_PATTERNS = config.get("barbell_n_patterns", PARAM_DEFAULTS["barbell_n_patterns"])
BARBELL_THREADS = config.get("barbell_threads", PARAM_DEFAULTS["barbell_threads"])

REMOVE_M13 = bool(config.get("remove_m13", True))
M13_MISMATCHES = int(config.get("m13_mismatches", 1))
M13_THREADS = int(config.get("m13_filter_threads", 4))
M13_FASTA = config.get("m13_fasta", "adapters_primers/M13_segment_only.fa")
if REMOVE_M13 and not Path(M13_FASTA).exists():
    raise FileNotFoundError(f"M13 motif file not found: {M13_FASTA}")
M13_LENGTH_CUTOFF = int(config.get("m13_length_cutoff", 1000))   # bp; reads < cutoff are "short"
M13_END_FRACTION = float(config.get("m13_end_fraction", 0.10))   # long reads: check first 10% of read

AS_THREADS = config.get("amplicon_sorter_threads", PARAM_DEFAULTS["amplicon_sorter_threads"])
PRIMER_REMOVAL_THREADS = config.get("primer_removal_threads", PARAM_DEFAULTS["primer_removal_threads"])
pybarrnap_THREADS = config.get("pybarrnap_threads", PARAM_DEFAULTS["pybarrnap_threads"])

_mac_cfg = config.get("mac", False)
if isinstance(_mac_cfg, str):
    # tolerate quoted values such as "true" / "false" / "yes"
    _mac_cfg = _mac_cfg.strip().lower() in ("true", "yes", "1")
MAC = bool(_mac_cfg)

# ----------------------------------------
# Amplicon decision schema
# ----------------------------------------
_amplicon_types_cfg = config.get("amplicon_types")
if not _amplicon_types_cfg:
    raise ValueError(
        "config 'amplicon_types' must define at least one of 'COIs'/'rRNAs', "
        "each with optional min_size/max_size, e.g.:\n"
        "amplicon_types:\n  COIs:\n    min_size: 300\n    max_size: 900"
    )

_VALID_AMPLICON_TYPES = ("COIs", "rRNAs")
unknown = set(_amplicon_types_cfg) - set(_VALID_AMPLICON_TYPES)
if unknown:
    raise ValueError(
        f"Invalid amplicon_types entries {sorted(unknown)}; "
        f"must be one or more of {_VALID_AMPLICON_TYPES}"
    )

AMPLICON_TYPES = [t for t in _VALID_AMPLICON_TYPES if t in _amplicon_types_cfg]

AMPLICON_SIZE_LIMITS = {}
for _t in AMPLICON_TYPES:
    _entry = _amplicon_types_cfg[_t] or {}
    AMPLICON_SIZE_LIMITS[_t] = {
        "min_size": _entry.get("min_size"),
        "max_size": _entry.get("max_size"),
    }

# ----------------------------------------
# Primer files per amplicon type
# ----------------------------------------
_primers_cfg = config.get("primers")
if not _primers_cfg:
    raise ValueError(
        "config 'primers' must map each amplicon_type to a mapping with 'r1' "
        "(linked primers, required) and 'r2' (unlinked primers, optional), e.g.:\n"
        "primers:\n"
        "  COIs:\n"
        "    r1: adapters_primers/COI_primers_r1.fasta\n"
        "    r2: adapters_primers/COI_primers_r2.fasta\n"
        "  rRNAs:\n"
        "    r1: adapters_primers/RNA_primers_r1.fasta"
     )

missing_primers = set(AMPLICON_TYPES) - set(_primers_cfg)
if missing_primers:
    raise ValueError(
        f"config 'primers' is missing entries for amplicon_types "
        f"{sorted(missing_primers)}; every configured amplicon_type needs "
        f"an 'r1' primer file (and optionally 'r2')"
    )

#PRIMER_FILES = {t: _primers_cfg[t] for t in AMPLICON_TYPES}
RUN_ROUND2 = bool(config.get("run_round2", False))

def resolve_primer_path(path):
    """Return an existing primer path, trying .fa/.fasta if the given one is missing."""
    p = Path(path)
    if p.exists():
        return str(p)
    for ext in (".fa", ".fasta"):
        alt = p.with_suffix(ext)
        if alt.exists():
            return str(alt)
    raise FileNotFoundError(f"Primer file not found (tried .fa/.fasta): {path}")


PRIMER_R1, PRIMER_R2 = {}, {}
for _t in AMPLICON_TYPES:
    _p = _primers_cfg[_t]
    if not isinstance(_p, dict) or "r1" not in _p:
        raise ValueError(
            f"config 'primers.{_t}' must be a mapping with 'r1' (linked "
            f"primers) and optionally 'r2' (unlinked primers)"
        )
    PRIMER_R1[_t] = resolve_primer_path(_p["r1"])
    PRIMER_R2[_t] = resolve_primer_path(_p["r2"]) if _p.get("r2") else None

# every primer file the residual-primer failsafe should screen against
PRIMER_FILES = {
    t: [PRIMER_R1[t]] + ([PRIMER_R2[t]] if PRIMER_R2[t] else [])
    for t in AMPLICON_TYPES
}


def read_fasta(path):
    records, header, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header, seq = line, []
            else:
                seq.append(line)
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def linked_cutadapt_args(path):
    """Round 1: build `-g FWD...REV` per pair ID (_A, _B, ...) in the headers."""
    fwd, rev = {}, {}
    for header, seq in read_fasta(path):
        store = fwd if "Forward" in header else rev if "Reverse" in header else None
        if store is None:
            continue
        for pid in re.findall(r"_([A-Z])(?=\s|$|_)", header):
            store[pid] = seq
    args = []
    for pid in sorted(set(fwd) | set(rev)):
        if pid in fwd and pid in rev:
            args.append(f"-g '{fwd[pid]}...{rev[pid]}'")
        else:
            print(f"WARNING: incomplete primer pair '{pid}' in {path}")
    if not args:
        raise ValueError(f"No complete Forward/Reverse pairs found in {path}")
    return " ".join(args)


def unlinked_cutadapt_args(paths):
    """Round 2: every primer from r1 ( r2) used unlinked (-g fwd, -a rev)."""
    fwd, rev = [], []
    for path in paths:
        for header, seq in read_fasta(path):
            if "Forward" in header:
                fwd.append(seq)
            elif "Reverse" in header:
                rev.append(seq)
    return " ".join(
        [f"-g '{s}'" for s in dict.fromkeys(fwd)]
        + [f"-a '{s}'" for s in dict.fromkeys(rev)]
    )


LINKED_ARGS = {t: linked_cutadapt_args(PRIMER_R1[t]) for t in AMPLICON_TYPES}
UNLINKED_ARGS = {t: unlinked_cutadapt_args(PRIMER_FILES[t]) for t in AMPLICON_TYPES}
# ----------------------------------------
# Static barcode combinations
# ----------------------------------------
def read_adapter_ids(path, prefix):
    """Read unique adapter IDs from FASTA headers and validate their prefix."""
    identifiers = []
    with open(path) as adapter_file:
        for line in adapter_file:
            if line.startswith(">"):
                identifier = line[1:].strip().split()[0]
                if not identifier.startswith(prefix):
                    raise ValueError(
                        f"Unexpected adapter ID '{identifier}' in {path}; "
                        f"expected prefix '{prefix}'"
                    )
                identifiers.append(identifier)
    if not identifiers or len(identifiers) != len(set(identifiers)):
        raise ValueError(f"Adapter FASTA must contain unique IDs: {path}")
    return sorted(identifiers)


SP5_IDENTIFIERS = read_adapter_ids(SP5_ADAPTERS, "SP5_")
SP27_IDENTIFIERS = read_adapter_ids(SP27_ADAPTERS, "SP27_")

COMBOS = [f"{sp27}_{sp5}" for sp27 in SP27_IDENTIFIERS for sp5 in SP5_IDENTIFIERS]

if not COMBOS:
    raise ValueError(f"No adapter combinations found in {SP5_ADAPTERS} / {SP27_ADAPTERS}")

# Raw demuxed + renamed reads (output of barbell_trim, input of m13_filter)
DEMUX_RAW_OUTPUTS = [
    f"{WORK_DIR}/barbell/{{sample}}/demuxed_renamed/{combo}_{{sample}}.fastq.gz"
    for combo in COMBOS
]

FINAL_TARGETS = []
for sample in SAMPLES:
    for combo in COMBOS:
        if "rRNAs" in AMPLICON_TYPES:
            FINAL_TARGETS.extend(
                [
                    os.path.join(WORK_DIR, "rRNA_genes", sample, f"{combo}_18S.fa"),
                    os.path.join(WORK_DIR, "rRNA_genes", sample, f"{combo}_28S.fa"),
                ]
            )
        if "COIs" in AMPLICON_TYPES:
            FINAL_TARGETS.append(
                os.path.join(WORK_DIR, "COI_gene", sample, f"{combo}_COI.fasta")
            )

# Round-2 rescued ("wrong primer") sequences, only when run_round2 is on
if RUN_ROUND2:
    for sample in SAMPLES:
        for combo in COMBOS:
            for amplicon_type in AMPLICON_TYPES:
                FINAL_TARGETS.append(
                    os.path.join(
                        WORK_DIR, "primerless", sample, combo, amplicon_type,
                        f"wrong_primers_{combo}.fasta",
                    )
                )

# ----------------------------------------
# BLAST settings
# ----------------------------------------
RUN_BLAST = bool(config.get("run_blast", True))
BLAST_DB = config.get("blast_db", "/mnt/shared/datasets/databases/ncbi/nt")  # fallback only
_blast_dbs_cfg = config.get("blast_dbs") or {}
BLAST_DBS = {t: _blast_dbs_cfg.get(t, BLAST_DB) for t in ("COI", "18S", "28S")}

BLAST_THREADS = int(config.get("blast_threads", 4))
BLAST_MAX_TARGETS = int(config.get("blast_max_target_seqs", 500))
BLAST_COI_PROGRAM = config.get("blast_coi_program", "tblastx")
BLAST_COI_GENCODE = int(config.get("blast_coi_gencode", 5))   # NCBI genetic code for the query. 5 is for invertebrates (not flatworms, but this is a known limitation)
BLAST_COI_RUNTIME = int(config.get("blast_coi_runtime_min", 1440))

BLAST_TARGETS = (
    (["COI"] if "COIs" in AMPLICON_TYPES else [])
    + (["18S", "28S"] if "rRNAs" in AMPLICON_TYPES else [])
)
for _t in BLAST_TARGETS:
    _db = Path(BLAST_DBS[_t])
    if not any(_db.parent.glob(_db.name + ".n*")):
        print(f"WARNING: no BLAST index files found for {_t} db '{_db}' (ignore if resolved via BLASTDB)")

def blast_query(wc):
    """Final FASTA that one BLAST job searches."""
    if wc.target == "COI":
        return f"{WORK_DIR}/COI_gene/{wc.sample}/{wc.combo}_COI.fasta"
    return f"{WORK_DIR}/rRNA_genes/{wc.sample}/{wc.combo}_{wc.target}.fa"

if RUN_BLAST:
    FINAL_TARGETS.extend(
        f"{WORK_DIR}/BLAST/{sample}/{combo}_{target}_blast_top5.tsv"
        for sample in SAMPLES
        for combo in COMBOS
        for target in BLAST_TARGETS
    )

# ----------------------------------------
# Rule: all
# ----------------------------------------
rule all:
    input:
        FINAL_TARGETS
# ----------------------------------------
# 1: Barbell annotate -> inspect -> filter
# ----------------------------------------
rule barbell_filter:
    input:
        fastq=lambda wc: str(sample_fastq_path(wc.sample))
    output:
        annotate=f"{WORK_DIR}/barbell/{{sample}}/annotate.tsv",
        patterns=f"{WORK_DIR}/barbell/{{sample}}/patterns.txt",
        filters=f"{WORK_DIR}/barbell/{{sample}}/filters.txt",
        filtered=f"{WORK_DIR}/barbell/{{sample}}/filtered.tsv"
    params:
        barbell=BARBELL_BIN,
        sp5=SP5_ADAPTERS,
        sp27=SP27_ADAPTERS,
        make_filters=BARBELL_MAKE_FILTERS,
        n_patterns=BARBELL_N_PATTERNS
    threads:
        BARBELL_THREADS
    conda:
        "envs/barbell.yaml"
    log:
        f"{WORK_DIR}/logs/barbell_filter_{{sample}}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.annotate}")" "$(dirname "{log}")"
        : > "{log}"

        "{params.barbell}" annotate -i "{input.fastq}" -t {threads} -o "{output.annotate}" \
            -b Ftag,Rtag -q "{params.sp5},{params.sp27}" --verbose \
            >> "{log}" 2>&1

        "{params.barbell}" inspect -i "{output.annotate}" -n {params.n_patterns} \
            > "{output.patterns}" 2>> "{log}"

        python "{params.make_filters}" "{output.patterns}" \
            -o "{output.filters}" >> "{log}" 2>&1

        "{params.barbell}" filter -i "{output.annotate}" -o "{output.filtered}" \
            -f "{output.filters}" >> "{log}" 2>&1
        """

# ----------------------------------------
# 2: Barbell trim + rename to {combo}_{sample}.fastq.gz (no M13 filtering)
# ----------------------------------------
rule barbell_trim:
    input:
        fastq=lambda wc: str(sample_fastq_path(wc.sample)),
        filtered=f"{WORK_DIR}/barbell/{{sample}}/filtered.tsv"
    output:
        fastqs=DEMUX_RAW_OUTPUTS
    params:
        barbell=BARBELL_BIN,
        demux_dir=lambda wc: f"{WORK_DIR}/barbell/{wc.sample}/demuxed",
        sp5_ids=" ".join(SP5_IDENTIFIERS),
        sp27_ids=" ".join(SP27_IDENTIFIERS)
    threads:
        1
    conda:
        "envs/barbell.yaml"
    log:
        f"{WORK_DIR}/logs/barbell_trim_{{sample}}.log"
    shell:
        r"""
        set -euo pipefail
        outdir="$(dirname "{output.fastqs[0]}")"
        mkdir -p "$outdir" "{params.demux_dir}" "$(dirname "{log}")"
        : > "{log}"

        # clear leftovers from earlier runs so stale reads are never picked up
        rm -f "{params.demux_dir}"/*.trimmed.fastq

        "{params.barbell}" trim --sort-labels --flip --no-orientation \
            -i "{input.filtered}" -r "{input.fastq}" \
            -o "{params.demux_dir}/" >> "{log}" 2>&1

        for sp27 in {params.sp27_ids}; do
            for sp5 in {params.sp5_ids}; do
                src="{params.demux_dir}/${{sp27}}__${{sp5}}.trimmed.fastq"
                dest="$outdir/${{sp27}}_${{sp5}}_{wildcards.sample}.fastq.gz"

                if [ -f "$src" ]; then
                    gzip -c "$src" > "$dest"
                else
                    echo "no reads: ${{sp27}}_${{sp5}}" >> "{log}"
                    : | gzip -c > "$dest"
                fi
            done
        done
        """


# ----------------------------------------
# 2.1: M13 filter (length-aware), one job per (sample, combo)
#   - reads <  cutoff bp : drop if M13 is found anywhere
#   - reads >= cutoff bp : drop only if an M13 match starts within the
#                          first M13_END_FRACTION of the read
# ----------------------------------------
rule m13_filter:
    input:
        fastq=f"{WORK_DIR}/barbell/{{sample}}/demuxed_renamed/{{combo}}_{{sample}}.fastq.gz",
        m13=[M13_FASTA] if REMOVE_M13 else []
    output:
        fastq=f"{WORK_DIR}/barbell/{{sample}}/demux_M13_filtered/{{combo}}_{{sample}}.fastq.gz",
        summary=f"{WORK_DIR}/barbell/{{sample}}/m13_summary/{{combo}}_m13_filter_summary.tsv"
    params:
        remove_m13="1" if REMOVE_M13 else "0",
        mm=M13_MISMATCHES,
        cutoff=M13_LENGTH_CUTOFF,
        frac=M13_END_FRACTION
    threads:
        M13_THREADS
    conda:
        "envs/barbell.yaml"
    log:
        f"{WORK_DIR}/logs/m13_filter_{{sample}}_{{combo}}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.fastq}")" "$(dirname "{output.summary}")" "$(dirname "{log}")"
        : > "{log}"
        tmp="$(mktemp -d)"
        trap 'rm -rf "$tmp"' EXIT

        name="$(basename "{output.fastq}")"
        printf "file\treads_in\treads_short\treads_long\tremoved_short\tremoved_long\treads_out\n" \
            > "{output.summary}"

        # read ID + length for every read
        seqkit fx2tab -n -i -l -j {threads} "{input.fastq}" > "$tmp/lens.tsv"
        # $(( )) strips the space padding macOS wc -l adds
        n_in=$(( $(wc -l < "$tmp/lens.tsv") ))

        if [ "$n_in" -eq 0 ]; then
            echo "no reads: {wildcards.combo}" >> "{log}"
            : | gzip -c > "{output.fastq}"
            printf "%s\t0\t0\t0\t0\t0\t0\n" "$name" >> "{output.summary}"
            exit 0
        fi

        n_short=$(( $(awk -F'\t' -v c={params.cutoff} '$2 < c' "$tmp/lens.tsv" | wc -l) ))
        n_long=$(( n_in - n_short ))
        : > "$tmp/ids.txt"
        : > "$tmp/flagged.tsv"

        if [ "{params.remove_m13}" = "1" ]; then
            # columns kept from seqkit locate: seqID (1), start (5; 1-based)
            seqkit locate -j {threads} -P -m {params.mm} -f "{input.m13}" "{input.fastq}" \
                | tail -n +2 | cut -f1,5 > "$tmp/hits.tsv" || true

            # emit "<id>\tS" (short read with any M13) or "<id>\tL" (long read with
            # M13 starting in the first fraction of the read)
            awk -F'\t' -v c={params.cutoff} -v f={params.frac} '
                NR == FNR {{ len[$1] = $2; next }}
                {{
                    if (len[$1] < c)              print $1 "\tS"
                    else if ($2 <= f * len[$1])   print $1 "\tL"
                }}
            ' "$tmp/lens.tsv" "$tmp/hits.tsv" | sort -u > "$tmp/flagged.tsv"

            cut -f1 "$tmp/flagged.tsv" | sort -u > "$tmp/ids.txt"
        fi

        rm_short=$(( $(awk -F'\t' '$2 == "S"' "$tmp/flagged.tsv" | wc -l) ))
        rm_long=$(( $(awk -F'\t' '$2 == "L"' "$tmp/flagged.tsv" | wc -l) ))

        if [ -s "$tmp/ids.txt" ]; then
            seqkit grep -j {threads} -v -f "$tmp/ids.txt" "{input.fastq}" -o "{output.fastq}" >> "{log}" 2>&1
        else
            cp "{input.fastq}" "{output.fastq}"
        fi

        # gzip -dc rather than zcat: macOS zcat expects .Z files
        n_out=$(( $(gzip -dc "{output.fastq}" | wc -l) / 4 ))
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
            "$name" "$n_in" "$n_short" "$n_long" "$rm_short" "$rm_long" "$n_out" >> "{output.summary}"
        """


# ----------------------------------------
# 3: AmpliconSorter
# ----------------------------------------
rule amplicon_sorter:
    """
    Cluster and sort amplicons by sequence similarity and size.
    One job runs per (sample, combo, amplicon_type) discovered/configured,
    each with its own size filter from AMPLICON_SIZE_LIMITS, so a single
    workflow run can produce both COI and rRNA outputs from the same
    demuxed reads when both are listed in config `amplicon_types`.
    """
    input:
        fastq=lambda wc: os.path.join(
            WORK_DIR, 
            "barbell", 
            wc.sample, 
            "demux_M13_filtered",
            f"{wc.combo}_{wc.sample}.fastq.gz"
        )

    params:
        min_flag=lambda wc: (
            f"-min {AMPLICON_SIZE_LIMITS[wc.amplicon_type]['min_size']}"
            if AMPLICON_SIZE_LIMITS[wc.amplicon_type]["min_size"] is not None
            else ""
        ),
        max_flag=lambda wc: (
            f"-max {AMPLICON_SIZE_LIMITS[wc.amplicon_type]['max_size']}"
            if AMPLICON_SIZE_LIMITS[wc.amplicon_type]["max_size"] is not None
            else ""
        ),
        mac_flag="-mac" if MAC else ""
    output:
        consensus=(
            f"{WORK_DIR}/amplicon_sorted/"
            f"{{sample}}/{{combo}}/"
            f"{{amplicon_type}}/{{combo}}_consensus_{{amplicon_type}}.fasta"
        )
    threads:
        AS_THREADS
    conda:
        "envs/amplicon_sorter.yaml"
    log:
        f"{WORK_DIR}/logs/"
        f"amplicon_sorter_{{sample}}_{{combo}}_{{amplicon_type}}.log"
    shell:
        r"""
        set -euo pipefail

        outdir="$(dirname "{output.consensus}")"
        mkdir -p "$outdir"
        mkdir -p "$(dirname "{log}")"
        mkdir -p "{WORK_DIR}/failures"

        cmd=(
            python
            scripts/auxiliary_code/amplicon_sorter.py
            -i "{input.fastq}"
            -o "$outdir"
            -ar
            {params.mac_flag}
            -np {threads}
            {params.min_flag}
            {params.max_flag}
        )

        if ! "${{cmd[@]}}" > "{log}" 2>&1; then
            echo -e "{wildcards.sample}\t{wildcards.combo}\t{wildcards.amplicon_type}\tamplicon_sorter\t{log}" >> "{WORK_DIR}/failures/failures.tsv"
            touch "{output.consensus}"
            exit 0
        fi

        if [ ! -f "$outdir/consensusfile.fasta" ]; then
            echo -e "{wildcards.sample}\t{wildcards.combo}\t{wildcards.amplicon_type}\tamplicon_sorter\t{log}" >> "{WORK_DIR}/failures/failures.tsv"
            touch "{output.consensus}"
            exit 0
        fi

        awk -v combo="{wildcards.combo}" \
            -v dataset="{wildcards.sample}" \
            -v label="{wildcards.sample}" \
            '
        /^>/ {{
            prefix = ">consensus_" combo "_" dataset "_"
            if (index($0, prefix) == 1) {{
                suffix = substr($0, length(prefix) + 1)
                gsub(/[()]/, "_", suffix)
                split(suffix, fields, "_")
                if (fields[1] ~ /^[0-9]+$/ && fields[2] ~ /^[0-9]+$/ && fields[3] ~ /^[0-9]+$/) {{
                    $0 = ">consensus_" combo "_" label \
                        "_pass_group" fields[1] "_sub" fields[2] "_readcount_" fields[3]
                }}
            }}
        }}
        {{ print }}
                ' "$outdir/consensusfile.fasta" \
                        > "{output.consensus}"

        rm -f "$outdir/consensusfile.fasta"
        """
# ----------------------------------------
# 4: Primer removal
# ----------------------------------------
rule primer_removal:
    """
    Remove primers from consensus sequences using cutadapt.
    One job runs per (sample, combo, amplicon_type), using the r1/r2 primer
    files configured for that amplicon_type.
    Round 1: trim linked primer pairs (-g FWD...REV); reads lacking a full
    pair go to the untrimmed file.
    Failsafe: drop sequences with residual primers in the terminal 100 bp.
    Round 2 (optional, config run_round2): trim the untrimmed reads with
    unlinked primers, written to wrong_primers_<combo>.fasta.
    """
    input:
        fasta=(
            f"{WORK_DIR}/amplicon_sorted/"
            f"{{sample}}/{{combo}}/"
            f"{{amplicon_type}}/{{combo}}_consensus_{{amplicon_type}}.fasta"
        ),
        primers=lambda wc: PRIMER_FILES[wc.amplicon_type]
    output:
        fasta=(
            f"{WORK_DIR}/primerless/"
            f"{{sample}}/{{combo}}/"
            f"{{amplicon_type}}/cleaned_amplicon_{{combo}}.fasta"),
        round1=(
            f"{WORK_DIR}/primerless/"
            f"{{sample}}/{{combo}}/"
            f"{{amplicon_type}}/round1_amplicon_{{combo}}.fasta"
        ),
        untrimmed=temp(
            f"{WORK_DIR}/primerless/"
            f"{{sample}}/{{combo}}/"
            f"{{amplicon_type}}/untrimmed_round1_{{combo}}.fasta"
        ),
        wrong=(
            f"{WORK_DIR}/primerless/{{sample}}/{{combo}}/{{amplicon_type}}/wrong_primers_{{combo}}.fasta"
            if RUN_ROUND2 else
            temp(f"{WORK_DIR}/primerless/{{sample}}/{{combo}}/{{amplicon_type}}/wrong_primers_{{combo}}.fasta")
        )
    params:
        linked=lambda wc: LINKED_ARGS[wc.amplicon_type],
        unlinked=lambda wc: UNLINKED_ARGS[wc.amplicon_type],
        run_round2="1" if RUN_ROUND2 else "0"
    threads:
        PRIMER_REMOVAL_THREADS
    conda:
        "envs/cutadapt.yaml"
    log:
        f"{WORK_DIR}/logs/"
        f"primer_removal_{{sample}}_{{combo}}_{{amplicon_type}}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.fasta}")"
        mkdir -p "$(dirname "{log}")"
        : > "{log}"
        tmp="$(mktemp -d)"
        trap 'rm -rf "$tmp"' EXIT

        # ---- Round 1: linked primer pairs ----
        echo "--- Round 1: linked primers ---" >> "{log}"
        cutadapt \
            -j {threads} \
            {params.linked} \
            --untrimmed-output "{output.untrimmed}" \
            -o "{output.round1}" \
            "{input.fasta}" \
            >> "{log}" 2>&1

        # ---- Failsafe: residual primers in terminal 100 bp ----
        if [ -s "{output.round1}" ]; then
            seqkit subseq -r 1:100 "{output.round1}" > "$tmp/ends.fa"
            seqkit subseq -r -100:-1 "{output.round1}" >> "$tmp/ends.fa"
            cat {input.primers} > "$tmp/primers.fa"
            seqkit locate -d -f "$tmp/primers.fa" "$tmp/ends.fa" \
                | tail -n +2 | cut -f1 | sort -u > "$tmp/hits.txt" || true
            if [ -s "$tmp/hits.txt" ]; then
                echo "WARNING: removing $(wc -l < "$tmp/hits.txt") sequence(s) with residual primers" >> "{log}"
                seqkit grep -v -f "$tmp/hits.txt" "{output.round1}" > "$tmp/screened.fa"
            else
                echo "Failsafe passed: no residual primers" >> "{log}"
                cp "{output.round1}" "$tmp/screened.fa"
            fi
        else
            echo "WARNING: no sequences produced in Round 1" >> "{log}"
            : > "$tmp/screened.fa"
        fi

        # Drop any zero-length records
        seqkit seq -m 1 "$tmp/screened.fa" > "{output.fasta}"

        # ---- Round 2 (optional): unlinked primers on untrimmed reads ----
        if [ "{params.run_round2}" = "1" ] && [ -s "{output.untrimmed}" ]; then
            echo "--- Round 2: unlinked primers ---" >> "{log}"
            cutadapt \
                -j {threads} \
                {params.unlinked} \
                -o "{output.wrong}" \
                "{output.untrimmed}" \
                >> "{log}" 2>&1
        else
            : > "{output.wrong}"
        fi

        echo "Primer removal complete for {wildcards.sample}/{wildcards.combo}/{wildcards.amplicon_type}" >> "{log}"
        """

# ----------------------------------------
# 5a: Extract rRNAs
# ----------------------------------------
rule pybarrnap_extract:
    """
    Extract 18S and 28S rRNA sequences using pybarrnap.
    """
    input:
        fasta=(
            f"{WORK_DIR}/primerless/"
            f"{{sample}}/{{combo}}/"
            f"rRNAs/cleaned_amplicon_{{combo}}.fasta"
        )
    output:
        fasta_18s=(
            f"{WORK_DIR}/rRNA_genes/"
            f"{{sample}}/{{combo}}_18S.fa"
        ),
        fasta_28s=(
            f"{WORK_DIR}/rRNA_genes/"
            f"{{sample}}/{{combo}}_28S.fa"
        ),
        filtered_fasta=temp(
            f"{WORK_DIR}/rRNA_genes/"
            f"{{sample}}/{{combo}}_pybarrnap_nonempty.fa"
        ),
        pybarrnap_fasta=temp(
            f"{WORK_DIR}/rRNA_genes/"
            f"{{sample}}/{{combo}}_pybarrnap_euk.fa"
        ),
        pybarrnap_gff=temp(
            f"{WORK_DIR}/rRNA_genes/"
            f"{{sample}}/{{combo}}_pybarrnap_euk.gff3"
        )
    threads:
        pybarrnap_THREADS
    conda:
        "envs/pybarrnap.yaml"
    log:
        f"{WORK_DIR}/logs/"
        f"pybarrnap_{{sample}}_{{combo}}.log"
    shell:
        r"""
        set -euo pipefail
        outdir="$(dirname "{output.fasta_18s}")"
        mkdir -p "$outdir"
        mkdir -p "$(dirname "{log}")"

        seqkit seq -m 10 "{input.fasta}" > "{output.filtered_fasta}"
        if [ ! -s "{output.filtered_fasta}" ]; then
            echo "WARNING: {input.fasta} contains no FASTA entries at least 10 bp long, skipping pybarrnap" > "{log}"
            touch "{output.fasta_18s}" "{output.fasta_28s}" \
                "{output.pybarrnap_fasta}" "{output.pybarrnap_gff}"
            exit 0
        fi

        pybarrnap \
            -k euk \
            -a \
            --threads {threads} \
            -o "{output.pybarrnap_fasta}" \
            "{output.filtered_fasta}" \
            > "{output.pybarrnap_gff}" \
            2> "{log}"

        seqkit grep \
            -r \
            -p "18S_rRNA" \
            "{output.pybarrnap_fasta}" \
            > "{output.fasta_18s}" \
            2>> "{log}" || true
        
        seqkit grep \
            -r \
            -p "28S_rRNA" \
            "{output.pybarrnap_fasta}" \
            > "{output.fasta_28s}" \
            2>> "{log}" || true
        """
# ----------------------------------------
# 5b: Reorganize COIs
# ----------------------------------------
rule reorganize_cois:
    """
    Copy the primer-cleaned COI FASTA into the final
    COI_gene output directory.
    """
    input:
        fasta=(
            f"{WORK_DIR}/primerless/"
            f"{{sample}}/{{combo}}/"
            f"COIs/cleaned_amplicon_{{combo}}.fasta"
        )
    output:
        fasta=(
            f"{WORK_DIR}/COI_gene/"
            f"{{sample}}/{{combo}}_COI.fasta"
        )
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.fasta}")"
        cp \
            "{input.fasta}" \
            "{output.fasta}"
        """

# ----------------------------------------
# 6: BLAST (one job per final FASTA)
# ----------------------------------------
rule blast:
    """
    BLAST one final FASTA (COI, 18S or 28S for one sample/combo) against nt
    and keep the top 5 hits per query by e-value.
    """
    input:
        fasta=blast_query
    output:
        blast=f"{WORK_DIR}/BLAST/{{sample}}/{{combo}}_{{target}}_blast.tsv",
        top5=f"{WORK_DIR}/BLAST/{{sample}}/{{combo}}_{{target}}_blast_top5.tsv"
    wildcard_constraints:
        target="COI|18S|28S"
    params:
        db=lambda wc: BLAST_DBS[wc.target],
        max_targets=BLAST_MAX_TARGETS,
        program=lambda wc: BLAST_COI_PROGRAM if wc.target == "COI" else "blastn",
        extra=lambda wc: f"-query_gencode {BLAST_COI_GENCODE}"
                         if wc.target == "COI" and BLAST_COI_PROGRAM == "tblastx" else ""
    threads:
        BLAST_THREADS
    conda:
        "envs/blast.yaml"
    log:
        f"{WORK_DIR}/logs/blast_{{sample}}_{{combo}}_{{target}}.log"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.blast}")" "$(dirname "{log}")"
        : > "{log}"

        # empty query (no consensus for this well): write empty outputs, skip BLAST
        if [ ! -s "{input.fasta}" ]; then
            echo "Empty query, skipping BLAST: {input.fasta}" >> "{log}"
            : > "{output.blast}"
            : > "{output.top5}"
            exit 0
        fi

        {params.program} \
            -max_target_seqs {params.max_targets} \
            -out "{output.blast}" \
            -outfmt "6 qseqid qlen sseqid evalue bitscore pident" \
            -db "{params.db}" \
            -num_threads {threads} \
            {params.extra} \
            -query "{input.fasta}" >> "{log}" 2>&1

        # top 5 hits per query by e-value
        sort -k1,1 -k4,4g "{output.blast}" \
            | awk '{{ key=$1; if (key!=prev) {{count=0; prev=key}} count++; if (count<=5) print }}' \
            > "{output.top5}"
        """
