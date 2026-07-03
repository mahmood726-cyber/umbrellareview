"""Command-line interface for the umbrella-review engine.

Examples
--------
Run an analysis on one of the built-in datasets and print a report::

    python -m umbrella run data/statins.json

Emit the full verdict as JSON (for piping into another tool)::

    python -m umbrella run data/statins.json --json

List the built-in example datasets::

    python -m umbrella examples
"""
import argparse
import json
import os
import sys

from umbrella.io import load_reviews, dataset_name, DatasetError
from umbrella.pipeline import run_umbrella
from umbrella.serialize import verdict_to_dict
from umbrella.validation import ValidationError

# Built-in datasets shipped under data/ (resolved relative to the repo root).
_DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
_BUILTIN = ["statins.json", "sglt2i.json", "ivermectin.json"]


def _format_report(name, reviews, verdict):
    lines = []
    lines.append(f"Umbrella review: {name}")
    lines.append("=" * (17 + len(name)))
    lines.append(f"Reviews analysed : {verdict.overlap.n_reviews}")
    lines.append(
        f"Study overlap    : CCA={verdict.overlap.cca:.4f} ({verdict.overlap.groove}), "
        f"{verdict.overlap.n_unique_studies} unique studies / "
        f"{verdict.overlap.n_total_citations} citations"
    )
    confs = ", ".join(f"{a.review_id}={a.confidence}" for a in verdict.amstar_results)
    lines.append(f"AMSTAR-2         : {confs}")
    c = verdict.concordance
    lines.append(
        f"Meta-meta effect : {c.meta_meta_theta:.4f} (SE {c.meta_meta_se:.4f}), "
        f"I2={c.meta_meta_i2:.1f}%"
    )
    lines.append(
        f"Quality-weighted : {c.quality_weighted_theta:.4f} "
        f"[{c.quality_weighted_ci[0]:.4f}, {c.quality_weighted_ci[1]:.4f}]"
    )
    lines.append(f"Discordance      : {verdict.discordance.overall_discordance}")
    for fac in verdict.discordance.factors:
        if fac.contribution > 0:
            lines.append(f"    - {fac.factor}: {fac.contribution:.1f}%")
    lines.append(f"Certification    : {verdict.certification} (input hash {verdict.input_hash})")
    lines.append("")
    lines.append("Recommendation:")
    lines.append("  " + verdict.recommendation)
    return "\n".join(lines)


def _cmd_run(args):
    try:
        reviews = load_reviews(args.dataset)
    except DatasetError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        verdict = run_umbrella(reviews)
    except ValidationError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if args.json:
        print(json.dumps(verdict_to_dict(verdict), indent=2, sort_keys=True))
    else:
        print(_format_report(dataset_name(args.dataset), reviews, verdict))
    return 0


def _cmd_examples(args):
    for fname in _BUILTIN:
        path = os.path.join(_DATA_DIR, fname)
        if os.path.exists(path):
            print(f"{fname:16s} {dataset_name(path)}")
        else:  # pragma: no cover - only if data files removed
            print(f"{fname:16s} (missing)")
    return 0


def build_parser():
    parser = argparse.ArgumentParser(
        prog="umbrella",
        description="Umbrella-review engine: overlap (CCA/GROOVE), AMSTAR-2, "
        "meta-meta-analysis and discordance decomposition.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="run an umbrella review on a dataset file")
    p_run.add_argument("dataset", help="path to a JSON dataset ({'reviews': [...]})")
    p_run.add_argument("--json", action="store_true", help="emit the full verdict as JSON")
    p_run.set_defaults(func=_cmd_run)

    p_ex = sub.add_parser("examples", help="list built-in example datasets")
    p_ex.set_defaults(func=_cmd_examples)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
