#!/usr/bin/env python3
"""Print the territory (bp) of a BED file after merging overlapping intervals.

Matches Picard's BAIT_TERRITORY / TARGET_TERRITORY definition.
"""
import gzip
import sys
from collections import defaultdict


def read_bed(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            yield f[0], int(f[1]), int(f[2])


def territory(path):
    by_chrom = defaultdict(list)
    for c, s, e in read_bed(path):
        by_chrom[c].append((s, e))
    total = 0
    for ivs in by_chrom.values():
        ivs.sort()
        cs, ce = ivs[0]
        for s, e in ivs[1:]:
            if s <= ce:  # overlapping or abutting
                ce = max(ce, e)
            else:
                total += ce - cs
                cs, ce = s, e
        total += ce - cs
    return total


if __name__ == "__main__":
    print(territory(sys.argv[1]))
