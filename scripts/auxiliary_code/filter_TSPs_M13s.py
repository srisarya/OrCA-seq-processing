#!/usr/bin/env python3
"""
Write the IDs of reads to discard, based on primer and M13 hits.

A read fails if it:
  - lacks a forward and/or reverse primer
  - has more than one forward or reverse primer hit (after ignoring nested
    sites: 28S hits if there is exactly one 18S+ forward and one 18S+ reverse;
    Sauron hits if there is exactly one Moorea forward and one COI reverse)
  - has a mismatched primer pair
  - has the primers in the wrong order (or overlapping)
  - is COI and has any M13 hit
  - is rRNA and has an M13 hit extending outside the primers

Inputs (tab-separated, no header, 1-based inclusive coordinates):
  --lens         read_id, length
  --primer-hits  read_id, primer_name, strand, start, end
  --m13-hits     read_id, start, end
"""
import argparse
from collections import defaultdict

# primer FASTA name -> (amplicon, direction)
PRIMERS = {
    "SSU_F04|18S_5.8S_28S_part_Forward_A": ("18S+", "fwd"),
    "28S_3RC|18S_5.8S_28S_part_Reverse_A": ("18S+", "rvs"),
    "F63.2|28S_Forward_B": ("28Ssolo", "fwd"),
    "R3264.2|28S_Reverse_B": ("28Ssolo", "rvs"),
    "jgLCO1490|Moorea_Forward_A": ("COI", "fwd"),
    "COI-Sauron-S878|Sauron_Forward_B": ("COI", "fwd"),
    "jgHCO2198|Moorea_and_Sauron_Reverse_A_B": ("COI", "rvs"),
}
# strand on which each direction is expected to match
STRAND = {"fwd": "+", "rvs": "+"}
MOOREA = "jgLCO1490|Moorea_Forward_A"
SAURON = "COI-Sauron-S878|Sauron_Forward_B"


def rows(path):
    with open(path) as fh:
        for line in fh:
            if line.strip():
                yield line.rstrip("\n").split("\t")


def drop_nested(fwd, rvs):
    """Remove expected internal primer sites. Hits are (amplicon, start, end, name)."""
    if sum(h[0] == "18S+" for h in fwd) == 1 and sum(h[0] == "18S+" for h in rvs) == 1:
        fwd = [h for h in fwd if h[0] != "28Ssolo"]
        rvs = [h for h in rvs if h[0] != "28Ssolo"]
    if sum(h[0] == "28Ssolo" for h in fwd) == 1 and sum(h[0] == "28Ssolo" for h in rvs) == 1:
        fwd = [h for h in fwd if h[0] != "18S+"]
        rvs = [h for h in rvs if h[0] != "18S+"]
    if sum(h[3] == MOOREA for h in fwd) == 1 and sum(h[0] == "COI" for h in rvs) == 1:
        fwd = [h for h in fwd if h[3] != SAURON]
    return fwd, rvs


def fail_reason(primers, m13):
    fwd, rvs = drop_nested(primers["fwd"], primers["rvs"])
    if not fwd or not rvs:
        return "missing primer"
    if len(fwd) > 1 or len(rvs) > 1:
        return "multiple hits"
    (f_amp, f_start, f_end, _), (r_amp, r_start, r_end, _) = fwd[0], rvs[0]
    if f_amp != r_amp:
        return "primer pair mismatch"
    if f_end >= r_start:
        return "wrong order"
    if f_amp == "COI":
        return "bad M13" if m13 else None
    if any(start < f_start or end > r_end for start, end in m13):
        return "bad M13"
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("lens", "primer-hits", "m13-hits", "ids-out"):
        ap.add_argument(f"--{name}", required=True)
    args = ap.parse_args()

    primers = defaultdict(lambda: {"fwd": set(), "rvs": set()})
    for read_id, name, strand, start, end in rows(args.primer_hits):
        amplicon, direction = PRIMERS[name]
        if strand == STRAND[direction]:
            primers[read_id][direction].add((amplicon, int(start), int(end), name))

    m13 = defaultdict(list)
    for read_id, start, end in rows(args.m13_hits):
        m13[read_id].append((int(start), int(end)))

    with open(args.ids_out, "w") as out:
        for read_id, *_ in rows(args.lens):
            hits = primers.get(read_id, {"fwd": (), "rvs": ()})
            if fail_reason({k: list(v) for k, v in hits.items()}, m13.get(read_id, [])):
                out.write(read_id + "\n")


if __name__ == "__main__":
    main()

