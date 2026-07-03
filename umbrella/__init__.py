"""UmbrellaEngine: a toolkit for umbrella reviews (systematic reviews of reviews).

Public API
----------
The core end-to-end pipeline plus the input types and loaders most callers
need are re-exported here for convenience::

    from umbrella import run_umbrella, ReviewInput, load_reviews

    reviews = load_reviews("data/statins.json")
    verdict = run_umbrella(reviews)
    print(verdict.recommendation)
"""
from umbrella.models import (
    ReviewInput,
    UmbrellaVerdict,
    OverlapResult,
    AMSTARResult,
    ConcordanceResult,
    DiscordanceResult,
    DiscordanceFactor,
)
from umbrella.pipeline import run_umbrella
from umbrella.overlap import compute_overlap
from umbrella.amstar import score_amstar
from umbrella.concordance import compute_concordance
from umbrella.discordance import compute_discordance
from umbrella.io import load_reviews, parse_dataset, dataset_name, DatasetError
from umbrella.validation import validate_reviews, validate_review, ValidationError
from umbrella.serialize import verdict_to_dict

__version__ = "0.1.0"

__all__ = [
    "ReviewInput",
    "UmbrellaVerdict",
    "OverlapResult",
    "AMSTARResult",
    "ConcordanceResult",
    "DiscordanceResult",
    "DiscordanceFactor",
    "run_umbrella",
    "compute_overlap",
    "score_amstar",
    "compute_concordance",
    "compute_discordance",
    "load_reviews",
    "parse_dataset",
    "dataset_name",
    "DatasetError",
    "validate_reviews",
    "validate_review",
    "ValidationError",
    "verdict_to_dict",
    "__version__",
]
