import json

import pytest

from umbrella.io import load_reviews, parse_dataset, dataset_name, DatasetError
from umbrella.models import ReviewInput


def test_load_builtin_statins():
    reviews = load_reviews("data/statins.json")
    assert len(reviews) == 5
    assert all(isinstance(r, ReviewInput) for r in reviews)
    assert reviews[0].review_id == "CTT2012"


def test_dataset_name_reads_name_field():
    assert dataset_name("data/statins.json") == "Statins for Primary CV Prevention"


def test_parse_accepts_bare_list():
    reviews = parse_dataset(
        [{"review_id": "A", "theta": -0.5, "ci_lo": -0.8, "ci_hi": -0.2, "study_ids": ["s1"]}]
    )
    assert len(reviews) == 1
    assert reviews[0].review_id == "A"


def test_missing_reviews_key_raises():
    with pytest.raises(DatasetError, match="reviews"):
        parse_dataset({"name": "x"})


def test_unknown_field_raises():
    with pytest.raises(DatasetError, match="unknown field"):
        parse_dataset({"reviews": [{"review_id": "A", "theta": 0.1, "ci_lo": 0.0,
                                    "ci_hi": 0.2, "bogus": 1}]})


def test_missing_review_id_raises():
    with pytest.raises(DatasetError, match="review_id"):
        parse_dataset({"reviews": [{"theta": 0.1, "ci_lo": 0.0, "ci_hi": 0.2}]})


def test_file_not_found_raises():
    with pytest.raises(DatasetError, match="not found"):
        load_reviews("data/does_not_exist.json")


def test_invalid_json_raises(tmp_path):
    p = tmp_path / "bad.json"
    p.write_text("{not json", encoding="utf-8")
    with pytest.raises(DatasetError, match="invalid JSON"):
        load_reviews(str(p))
