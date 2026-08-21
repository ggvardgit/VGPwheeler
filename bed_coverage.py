#!/usr/bin/env python3
# Automate the BED coverage numbers we were calculating by hand.
# Needs bedtools on PATH.
#
#   python3 bed_coverage.py --fai genome.fna.fai A.bed B.bed
#   python3 bed_coverage.py --fai genome.fna.fai A.bed B.bed --intersection A_and_B.bed

import argparse
import os
import subprocess
import sys
import tempfile


# Determine the total genome size either from --genome-size or by summing contig lengths in a .fai file.
def genome_size(fai=None, size=None):
    if size is not None:
        return size
    total = 0
    with open(fai) as f:
        for line in f:
            total += int(line.split()[1])
    return total


# Copy only real BED data rows into outfile while skipping blanks, comment lines, and an optional named header.
def skip_header(infile, outfile):
    first = True
    for line in infile:
        if not line.strip() or line.startswith("#"):
            continue
        if first:
            first = False
            cols = line.split()
            # Named header looks like: chrom  chromStart  chromEnd ...
            try:
                int(cols[1])
                int(cols[2])
            except (ValueError, IndexError):
                continue
        outfile.write(line if line.endswith("\n") else line + "\n")


# Calculate merged BED coverage in base pairs by sorting intervals, merging overlaps, and summing interval lengths.
def merged_bases(bed):
    # Write a header-stripped temp BED for bedtools
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".bed") as tmp:
        tmp_path = tmp.name
        with open(bed) as fh:
            skip_header(fh, tmp)

    try:
        # Sort by chrom, then start
        p1 = subprocess.Popen(
            ["sort", "-k1,1", "-k2,2n", tmp_path],
            stdout=subprocess.PIPE,
        )
        # Merge overlapping / touching intervals
        p2 = subprocess.Popen(
            ["bedtools", "merge"],
            stdin=p1.stdout,
            stdout=subprocess.PIPE,
            text=True,
        )
        p1.stdout.close()
        # Sum lengths of merged intervals
        total = 0
        n_merged = 0
        for line in p2.stdout:
            c = line.split()
            total += int(c[2]) - int(c[1])
            n_merged += 1
        p2.wait()
        if p2.returncode != 0:
            raise RuntimeError("bedtools merge failed on " + bed)
    finally:
        # Always remove the temp file
        os.unlink(tmp_path)

    return total


# Count BED feature rows using the same blank-line, comment-line, and optional-header rules as skip_header().
def count_features(bed):
    n = 0
    with open(bed) as f:
        first = True
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            if first:
                first = False
                cols = line.split()
                try:
                    int(cols[1])
                    int(cols[2])
                except (ValueError, IndexError):
                    continue
            n += 1
    return n


# Run the command-line workflow: validate inputs, compute coverage values, and print the final reports.
def main():
    # Set up the command-line parser and define all supported inputs.
    ap = argparse.ArgumentParser()
    ap.add_argument("beds", nargs="+", help="BED files")

    # Require exactly one way to provide the genome size.
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--fai", help=".fai index")
    g.add_argument("--genome-size", type=int)

    # Add optional reporting controls before parsing the user-provided arguments.
    ap.add_argument("--intersection", help="precomputed intersection BED")
    ap.add_argument("--decimals", type=int, default=2)
    args = ap.parse_args()

    # Confirm that every requested BED path exists before starting any coverage calculations.
    for b in args.beds:
        if not os.path.isfile(b):
            sys.exit("missing BED: " + b)

    # Confirm that the optional intersection BED exists when the user provides one.
    if args.intersection and not os.path.isfile(args.intersection):
        sys.exit("missing intersection: " + args.intersection)

    # Resolve the genome size once so all percentage calculations use the same denominator.
    gsize = genome_size(args.fai, args.genome_size)
    print("genome size:", f"{gsize:,}", "bp")
    print()

    # Build one result row per input BED with feature counts and merged coverage in base pairs.
    results = []  # (name, n_features, merged_bp)
    for bed in args.beds:
        print("working on", bed, "...", flush=True)
        n = count_features(bed)
        bp = merged_bases(bed)
        results.append((os.path.basename(bed), n, bp))

    # If an intersection BED is supplied, calculate its feature count and merged coverage too.
    inter = None
    if args.intersection:
        print("working on intersection", args.intersection, "...", flush=True)
        n = count_features(args.intersection)
        bp = merged_bases(args.intersection)
        inter = (os.path.basename(args.intersection), n, bp)

    # Print the summary table header for feature counts, merged bases, and genome coverage percentage.
    print()
    print(f"{'file':<50} {'features':>12} {'merged_bp':>14} {'%_genome':>10}")
    print("-" * 90)

    # Print one formatted summary row for each input BED.
    for name, n, bp in results:
        pct = (bp / gsize) * 100
        print(f"{name:<50} {n:>12,} {bp:>14,} {pct:>10.{args.decimals}f}")

    # Add the intersection BED to the table when those statistics were calculated.
    if inter:
        name, n, bp = inter
        pct = (bp / gsize) * 100
        label = name + " [intersection]"
        print(f"{label:<50} {n:>12,} {bp:>14,} {pct:>10.{args.decimals}f}")

    # Report how much of each input BED's merged coverage is represented by the intersection.
    if inter:
        print()
        print("intersection as % of each input:")
        _, _, ibp = inter
        for name, n, bp in results:
            print(f"  {inter[0]} / {name} = {(ibp / bp) * 100:.{args.decimals}f}%")


# Run main when this file is executed directly
if __name__ == "__main__":
    main()
