#!/usr/bin/env python3
"""
BED coverage helper.

For each BED file:
  1. count features
  2. merge overlapping intervals
  3. sum covered bases
  4. report % of genome

Usage:
  python3 bed_coverage.py --fai genome.fna.fai A.bed B.bed
  python3 bed_coverage.py --fai genome.fna.fai A.bed B.bed --intersection A_and_B.bed --no-pairs
"""

import argparse
import sys
from collections import defaultdict
from pathlib import Path


def parse_args():
    # command-line options
    p = argparse.ArgumentParser(description="Merged BED coverage and genome percentages")
    p.add_argument("beds", nargs="+", metavar="BED", help="BED file(s)")
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--fai", type=Path, help="FASTA .fai (genome size = sum of lengths)")
    g.add_argument("--genome-size", type=int, help="genome size in bp")
    p.add_argument("--intersection", type=Path, help="optional precomputed intersection BED")
    p.add_argument("--no-pairs", action="store_true", help="skip pairwise A∩B calculation")
    p.add_argument("--decimals", type=int, default=2, help="percent decimal places")
    return p.parse_args()


def is_header(line):
    # true for blank lines, comments, track lines, or non-numeric start/end
    s = line.strip()
    if not s or s.startswith("#") or s.startswith("track") or s.startswith("browser"):
        return True
    parts = s.split("\t") if "\t" in s else s.split()
    if len(parts) < 3:
        return True
    try:
        int(parts[1])
        int(parts[2])
        return False
    except ValueError:
        return True


def load_bed(path):
    # read chrom/start/end into {chrom: [(start, end), ...]}
    by_chrom = defaultdict(list)
    n = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if is_header(line):
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) < 3:
                continue
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            if end < start:
                start, end = end, start
            by_chrom[chrom].append((start, end))
            n += 1
    return by_chrom, n


def merge_intervals(intervals):
    # sort and collapse overlaps / touching ends into one span
    intervals = sorted(intervals)
    if not intervals:
        return []
    out = [intervals[0]]
    for start, end in intervals[1:]:
        last_start, last_end = out[-1]
        if start <= last_end:
            out[-1] = (last_start, max(last_end, end))
        else:
            out.append((start, end))
    return out


def merge_all(by_chrom):
    # merge each chromosome on its own
    return {chrom: merge_intervals(ivs) for chrom, ivs in by_chrom.items()}


def covered_bp(by_chrom):
    # total unique bases after merging
    total = 0
    for ivs in by_chrom.values():
        for start, end in ivs:
            total += end - start
    return total


def intersect(a, b):
    # overlap between two merged BED sets, chrom by chrom
    out = {}
    for chrom, a_ivs in a.items():
        if chrom not in b:
            continue
        b_ivs = b[chrom]
        hits = []
        i = j = 0
        while i < len(a_ivs) and j < len(b_ivs):
            a_s, a_e = a_ivs[i]
            b_s, b_e = b_ivs[j]
            s = max(a_s, b_s)
            e = min(a_e, b_e)
            if s < e:
                hits.append((s, e))
            if a_e < b_e:
                i += 1
            else:
                j += 1
        if hits:
            out[chrom] = hits
    return out


def genome_size_from_fai(path):
    # sum contig lengths from column 2 of the .fai
    total = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 2:
                total += int(parts[1])
    return total


def pct(part, whole, decimals):
    # part as a percent of whole
    if whole == 0:
        return "n/a"
    return f"{(part / whole) * 100:.{decimals}f}"


def print_table(rows, headers):
    # left-aligned text table
    widths = [len(h) for h in headers]
    for row in rows:
        for i, cell in enumerate(row):
            widths[i] = max(widths[i], len(cell))
    fmt = "  ".join("{:<" + str(w) + "}" for w in widths)
    print(fmt.format(*headers))
    print(fmt.format(*("-" * w for w in widths)))
    for row in rows:
        print(fmt.format(*row))


def main():
    args = parse_args()
    beds = [Path(p) for p in args.beds]

    # make sure inputs exist
    for path in beds:
        if not path.is_file():
            print(f"error: BED not found: {path}", file=sys.stderr)
            return 1
    if args.intersection and not args.intersection.is_file():
        print(f"error: intersection BED not found: {args.intersection}", file=sys.stderr)
        return 1
    if args.fai and not args.fai.is_file():
        print(f"error: FAI not found: {args.fai}", file=sys.stderr)
        return 1

    # genome size
    if args.genome_size is not None:
        genome_size = args.genome_size
    else:
        genome_size = genome_size_from_fai(args.fai)

    if genome_size <= 0:
        print("error: genome size must be > 0", file=sys.stderr)
        return 1

    print(f"Genome size: {genome_size:,} bp")
    if args.fai:
        print(f"FAI: {args.fai}")
    print()

    # process each BED: load, merge, measure coverage
    loaded = []  # (path, feature_count, merged, covered_bp)
    rows = []
    for path in beds:
        print(f"Loading {path} ...", flush=True)
        raw, n = load_bed(path)
        merged = merge_all(raw)
        cov = covered_bp(merged)
        loaded.append((path, n, merged, cov))
        rows.append([path.name, f"{n:,}", f"{cov:,}", pct(cov, genome_size, args.decimals)])

    # optional precomputed intersection file
    inter_cov = None
    if args.intersection:
        print(f"Loading intersection {args.intersection} ...", flush=True)
        raw, n = load_bed(args.intersection)
        merged = merge_all(raw)
        inter_cov = covered_bp(merged)
        rows.append(
            [
                args.intersection.name + " [intersection]",
                f"{n:,}",
                f"{inter_cov:,}",
                pct(inter_cov, genome_size, args.decimals),
            ]
        )

    print()
    print_table(rows, ["file", "features", "merged_bp", "%_genome"])

    # intersection as % of each input BED
    if inter_cov is not None:
        print()
        print("Precomputed intersection as % of each input BED:")
        for path, _n, _merged, cov in loaded:
            print(
                f"  {args.intersection.name} / {path.name} = "
                f"{pct(inter_cov, cov, args.decimals)}%"
            )

    # pairwise intersections between input BEDs
    if not args.no_pairs and len(loaded) >= 2:
        print()
        print("Pairwise intersections (computed):")
        pair_rows = []
        for i in range(len(loaded)):
            for j in range(i + 1, len(loaded)):
                path_a, _na, merged_a, cov_a = loaded[i]
                path_b, _nb, merged_b, cov_b = loaded[j]
                print(f"  intersecting {path_a.name} ∩ {path_b.name} ...", flush=True)
                icov = covered_bp(intersect(merged_a, merged_b))
                pair_rows.append(
                    [
                        f"{path_a.name} ∩ {path_b.name}",
                        f"{icov:,}",
                        pct(icov, genome_size, args.decimals),
                        pct(icov, cov_a, args.decimals),
                        pct(icov, cov_b, args.decimals),
                    ]
                )
        print()
        print_table(pair_rows, ["pair", "merged_bp", "%_genome", "%_of_A", "%_of_B"])

    return 0


if __name__ == "__main__":
    sys.exit(main())
