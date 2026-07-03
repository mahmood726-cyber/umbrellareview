import math

import pytest

from umbrella.models import ReviewInput
from umbrella.validation import (
    validate_review,
    validate_reviews,
    ValidationError,
)
from umbrella.pipeline import run_umbrella


def _ok(rid, lo, hi, theta=None, **kw):
    if theta is None:
        theta = (lo + hi) / 2
    return ReviewInput(review_id=rid, theta=theta, ci_lo=lo, ci_hi=hi,
                       study_ids=kw.pop("study_ids", [f"{rid}_s1"]), **kw)


def test_valid_review_has_no_errors():
    assert validate_review(_ok("A", -0.8, -0.2)) == []


def test_swapped_ci_flagged():
    errs = validate_review(_ok("A", 0.5, 0.1, theta=0.3))
    assert any("ci_lo" in e and "<= ci_hi" in e for e in errs)


def test_theta_outside_ci_flagged():
    r = ReviewInput(review_id="A", theta=2.0, ci_lo=-0.5, ci_hi=0.5, study_ids=["s1"])
    errs = validate_review(r)
    assert any("outside its CI" in e for e in errs)


def test_nan_theta_flagged():
    r = ReviewInput(review_id="A", theta=math.nan, ci_lo=-0.5, ci_hi=0.5, study_ids=["s1"])
    errs = validate_review(r)
    assert any("theta" in e and "finite" in e for e in errs)


def test_duplicate_study_ids_flagged():
    r = ReviewInput(review_id="A", theta=0.0, ci_lo=-0.5, ci_hi=0.5,
                    study_ids=["s1", "s1"])
    errs = validate_review(r)
    assert any("duplicate" in e for e in errs)


def test_invalid_amstar_response_flagged():
    r = ReviewInput(review_id="A", theta=0.0, ci_lo=-0.5, ci_hi=0.5,
                    study_ids=["s1"], amstar_items={"1": "maybe"})
    errs = validate_review(r)
    assert any("invalid" in e.lower() for e in errs)


def test_invalid_amstar_item_number_flagged():
    r = ReviewInput(review_id="A", theta=0.0, ci_lo=-0.5, ci_hi=0.5,
                    study_ids=["s1"], amstar_items={"99": "yes"})
    errs = validate_review(r)
    assert any("99" in e for e in errs)


def test_too_few_reviews_raises():
    with pytest.raises(ValidationError, match="at least 2 reviews"):
        validate_reviews([_ok("A", -0.5, -0.1)])


def test_duplicate_review_ids_raises():
    with pytest.raises(ValidationError, match="duplicate review_id"):
        validate_reviews([_ok("A", -0.5, -0.1), _ok("A", -0.6, -0.2)])


def test_validate_reviews_returns_reviews_on_success():
    reviews = [_ok("A", -0.5, -0.1), _ok("B", -0.6, -0.2)]
    assert validate_reviews(reviews) == reviews


def test_run_umbrella_rejects_invalid_by_default():
    bad = [_ok("A", 0.8, 0.1, theta=0.4), _ok("B", -0.6, -0.2)]
    with pytest.raises(ValidationError):
        run_umbrella(bad)


def test_run_umbrella_skip_validation_flag():
    # With validate=False the pipeline must still run on well-formed input
    good = [_ok("A", -0.5, -0.1), _ok("B", -0.6, -0.2)]
    verdict = run_umbrella(good, validate=False)
    assert verdict.overlap.n_reviews == 2
