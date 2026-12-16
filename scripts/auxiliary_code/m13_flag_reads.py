#!/usr/bin/env python3
"""
Flag reads to discard based on M13 matches, using a length-dependent rule:

  - reads shorter than --cutoff : flagged if they have ANY M13 hit
  - reads >= --cutoff           : flagged only if an M13 hit falls in the first
                                  --frac of the read (1-based start <=
                                  frac * read length) OR in the last --frac
                                  (1-based end >= (1 - frac) * read length)

Inputs (tab-separated, no header):
  --lens  read_id <TAB> read_length
  --hits  read_id <TAB> match_start <TAB> match_end (1-based, inclusive),
          one line per M13 hit (may be empty)

Outputs:
  --ids-out     one flagged read ID per line (empty if none)
  --counts-out  one line: n_short  n_long  removed_short  removed_long
"""
import argparse


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lens", required=True)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--cutoff", type=int, default=1000)
    ap.add_argument("--frac", type=float, default=0.10)
    ap.add_argument("--ids-out", required=True)
    ap.add_argument("--counts-out", required=True)
    args = ap.parse_args()

    lengths = {}
    with open(args.lens) as lens_fh:
        for line in lens_fh:
            if not line.strip():
                continue
            read_id, length = line.rstrip("\n").split("\t")[:2]
            lengths[read_id] = int(length)

    n_short = sum(1 for n in lengths.values() if n < args.cutoff)
    n_long = len(lengths) - n_short

    flagged_short, flagged_long = set(), set()
    with open(args.hits) as hits_fh:
        for line in hits_fh:
            if not line.strip():
                continue
            read_id, start, end = line.rstrip("\n").split("\t")[:3]
            length = lengths.get(read_id)
            if length is None:
                continue
            if length < args.cutoff:
                flagged_short.add(read_id)
            elif (int(start) <= args.frac * length
                  or int(end) >= (1 - args.frac) * length):
                flagged_long.add(read_id)

    with open(args.ids_out, "w") as out:
        for read_id in sorted(flagged_short | flagged_long):
            out.write(read_id + "\n")

    with open(args.counts_out, "w") as out:
        out.write(f"{n_short}\t{n_long}\t{len(flagged_short)}\t{len(flagged_long)}\n")


if __name__ == "__main__":
    main()
