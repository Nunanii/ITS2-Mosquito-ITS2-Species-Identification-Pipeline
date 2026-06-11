#!/usr/bin/env python3
"""
summarize_runs.py

Merges per-barcode summary TSV files from all runs into a single combined
CSV.  Called at the end of the pipeline to give a one-table overview of
all samples.
"""

import argparse
import csv
import glob
import os
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", required=True,
                    help="Pipeline results/ directory")
    ap.add_argument("--out", required=True,
                    help="Output combined CSV path")
    args = ap.parse_args()

    pattern = os.path.join(args.results_dir, "*", "reports", "*_summary.tsv")
    files   = sorted(glob.glob(pattern))

    if not files:
        print(f"No summary files found in {args.results_dir}", file=sys.stderr)
        sys.exit(0)

    rows = []
    header = None

    for path in files:
        run_name = path.split(os.sep)[-3]
        try:
            with open(path) as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    if header is None:
                        header = ["Run"] + list(row.keys())
                    rows.append({"Run": run_name, **row})
        except Exception as e:
            print(f"  Warning: could not read {path}: {e}", file=sys.stderr)

    if not rows:
        print("No data rows found.", file=sys.stderr)
        sys.exit(0)

    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=header)
        writer.writeheader()
        writer.writerows(rows)

    print(f"  ✓ Combined summary: {len(rows)} barcodes → {args.out}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
