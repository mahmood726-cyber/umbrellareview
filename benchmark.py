#!/usr/bin/env python
"""Reproducible benchmark for the umbrella-review engine.

Runs the full :func:`umbrella.pipeline.run_umbrella` pipeline over every
built-in example dataset and prints a summary table of the headline outputs
(study overlap, meta-meta-analysis effect, discordance classification and
certification). The table is deterministic: the same datasets always produce
the same numbers, so it doubles as a regression fixture.

Usage
-----
    python benchmark.py                 # human-readable table to stdout
    python benchmark.py --csv out.csv   # also write a CSV
    python benchmark.py --json          # emit machine-readable JSON

The three datasets are the ones documented in the README:

* statins.json     - Statins for Primary CV Prevention (5 SRs, minor/major)
* sglt2i.json      - SGLT2i in Heart Failure (3 SRs, concordant)
* ivermectin.json  - Ivermectin for COVID-19 (4 SRs, major discordance)
"""
import argparse
import csv
import json
import os
import sys

from umbrella.io import load_reviews, dataset_name
from umbrella.pipeline import run_umbrella

_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
_DATASETS = ["statins.json", "sglt2i.json", "ivermectin.json"]

_COLUMNS = [
    ("dataset", "Dataset"),
    ("n_reviews", "k"),
    ("cca", "CCA"),
    ("groove", "GROOVE"),
    ("n_unique", "Studies"),
    ("meta_theta", "Effect"),
    ("meta_se", "SE"),
    ("i2", "I2%"),
    ("discordance", "Discordance"),
    ("certification", "Cert"),
]


def run_benchmark():
    """Run every built-in dataset and return a list of result rows (dicts)."""
    rows = []
    for fname in _DATASETS:
        path = os.path.join(_DATA_DIR, fname)
        reviews = load_reviews(path)
        verdict = run_umbrella(reviews)
        rows.append(
            {
                "dataset": dataset_name(path),
                "file": fname,
                "n_reviews": verdict.overlap.n_reviews,
                "cca": round(verdict.overlap.cca, 4),
                "groove": verdict.overlap.groove,
                "n_unique": verdict.overlap.n_unique_studies,
                "meta_theta": round(verdict.concordance.meta_meta_theta, 4),
                "meta_se": round(verdict.concordance.meta_meta_se, 4),
                "i2": round(verdict.concordance.meta_meta_i2, 1),
                "discordance": verdict.discordance.overall_discordance,
                "certification": verdict.certification,
                "input_hash": verdict.input_hash,
            }
        )
    return rows


def _format_table(rows):
    keys = [k for k, _ in _COLUMNS]
    headers = [h for _, h in _COLUMNS]
    cells = [[str(row[k]) for k in keys] for row in rows]
    widths = [max(len(headers[i]), *(len(c[i]) for c in cells)) for i in range(len(keys))]
    line = "  ".join(h.ljust(widths[i]) for i, h in enumerate(headers))
    sep = "  ".join("-" * widths[i] for i in range(len(keys)))
    out = [line, sep]
    for c in cells:
        out.append("  ".join(c[i].ljust(widths[i]) for i in range(len(keys))))
    return "\n".join(out)


def _write_csv(rows, path):
    keys = [k for k, _ in _COLUMNS] + ["file", "input_hash"]
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Umbrella-review engine benchmark")
    parser.add_argument("--csv", metavar="PATH", help="write results to a CSV file")
    parser.add_argument("--json", action="store_true", help="emit results as JSON")
    args = parser.parse_args(argv)

    rows = run_benchmark()

    if args.json:
        print(json.dumps(rows, indent=2, sort_keys=True))
    else:
        print("Umbrella-review engine benchmark (built-in datasets)\n")
        print(_format_table(rows))

    if args.csv:
        _write_csv(rows, args.csv)
        if not args.json:
            print(f"\nWrote {args.csv}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
