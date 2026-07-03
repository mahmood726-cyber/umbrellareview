"""Input validation for public entry points.

Validates :class:`~umbrella.models.ReviewInput` objects before they enter the
analysis pipeline, so malformed input fails loudly with an actionable message
instead of producing silently-wrong numbers (e.g. a swapped confidence
interval quietly inflating the pooled standard error).
"""
import math

from umbrella.amstar import ALL_ITEMS

_VALID_AMSTAR_CODES = {"yes", "no", "partial", "partial yes", "no meta-analysis"}


class ValidationError(ValueError):
    """Raised when review input fails validation."""


def _is_finite_number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def validate_review(review):
    """Validate a single :class:`ReviewInput`.

    Returns a list of human-readable error strings (empty if valid). Does not
    mutate the input.
    """
    errors = []
    rid = getattr(review, "review_id", None)
    tag = f"review '{rid}'" if rid else "review"

    if not rid or not isinstance(rid, str):
        errors.append("review_id must be a non-empty string")

    for name in ("theta", "ci_lo", "ci_hi", "se"):
        val = getattr(review, name, None)
        if not _is_finite_number(val):
            errors.append(f"{tag}: {name} must be a finite number (got {val!r})")

    # Only check ordering / width when both bounds are finite numbers.
    if _is_finite_number(review.ci_lo) and _is_finite_number(review.ci_hi):
        if review.ci_lo > review.ci_hi:
            errors.append(
                f"{tag}: ci_lo ({review.ci_lo}) must be <= ci_hi ({review.ci_hi})"
            )
        # theta should sit within its own confidence interval.
        if _is_finite_number(review.theta) and not (
            review.ci_lo - 1e-9 <= review.theta <= review.ci_hi + 1e-9
        ):
            errors.append(
                f"{tag}: theta ({review.theta}) lies outside its CI "
                f"[{review.ci_lo}, {review.ci_hi}]"
            )

    if _is_finite_number(review.se) and review.se < 0:
        errors.append(f"{tag}: se must be non-negative (got {review.se})")

    if not _is_finite_number(review.k) or int(review.k) < 0:
        errors.append(f"{tag}: k (number of studies) must be a non-negative integer")

    if not isinstance(review.study_ids, list):
        errors.append(f"{tag}: study_ids must be a list")
    else:
        if len(review.study_ids) != len(set(review.study_ids)):
            errors.append(f"{tag}: study_ids contains duplicate entries")

    if review.amstar_items:
        if not isinstance(review.amstar_items, dict):
            errors.append(f"{tag}: amstar_items must be a mapping of item -> response")
        else:
            for key, val in review.amstar_items.items():
                if str(key) not in ALL_ITEMS:
                    errors.append(
                        f"{tag}: AMSTAR item '{key}' is not one of 1-16"
                    )
                if str(val).strip().lower() not in _VALID_AMSTAR_CODES:
                    errors.append(
                        f"{tag}: AMSTAR item '{key}' has invalid response "
                        f"'{val}' (expected yes/no/partial)"
                    )
    return errors


def validate_reviews(reviews, min_reviews=2):
    """Validate a collection of reviews for umbrella analysis.

    Raises :class:`ValidationError` (aggregating every problem found) if the
    input is unusable. Returns the list of reviews unchanged on success so it
    can be used inline: ``reviews = validate_reviews(reviews)``.
    """
    try:
        reviews = list(reviews)
    except TypeError:
        raise ValidationError("reviews must be an iterable of ReviewInput objects")

    errors = []
    if len(reviews) < min_reviews:
        errors.append(
            f"umbrella review needs at least {min_reviews} reviews "
            f"(got {len(reviews)})"
        )

    ids = [getattr(r, "review_id", None) for r in reviews]
    dupes = {i for i in ids if i is not None and ids.count(i) > 1}
    if dupes:
        errors.append(f"duplicate review_id(s): {', '.join(sorted(dupes))}")

    for r in reviews:
        errors.extend(validate_review(r))

    if errors:
        raise ValidationError(
            "invalid umbrella-review input:\n  - " + "\n  - ".join(errors)
        )
    return reviews
