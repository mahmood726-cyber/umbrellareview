"""Loading umbrella-review datasets from disk.

The built-in examples under ``data/`` (and any user file following the same
schema) are loaded into :class:`~umbrella.models.ReviewInput` objects here.
This is the single supported on-disk format:

.. code-block:: json

    {
      "name": "Statins for Primary CV Prevention",
      "reviews": [
        {"review_id": "A", "theta": -0.3, "ci_lo": -0.4, "ci_hi": -0.2,
         "k": 27, "measure": "logOR", "study_ids": ["s1", "s2"]},
        ...
      ]
    }
"""
import json

from umbrella.models import ReviewInput

# Fields accepted by ReviewInput; anything else in a record is ignored with a
# clear error rather than crashing ReviewInput(**record).
_ALLOWED_FIELDS = set(ReviewInput.__dataclass_fields__.keys())


class DatasetError(ValueError):
    """Raised when a dataset file cannot be parsed into reviews."""


def _record_to_review(record, index):
    if not isinstance(record, dict):
        raise DatasetError(f"review #{index} must be a JSON object, got {type(record).__name__}")
    unknown = set(record) - _ALLOWED_FIELDS
    if unknown:
        raise DatasetError(
            f"review #{index} has unknown field(s): {', '.join(sorted(unknown))}. "
            f"Allowed: {', '.join(sorted(_ALLOWED_FIELDS))}"
        )
    if "review_id" not in record:
        raise DatasetError(f"review #{index} is missing required field 'review_id'")
    try:
        return ReviewInput(**record)
    except TypeError as exc:  # pragma: no cover - defensive
        raise DatasetError(f"review #{index} ({record.get('review_id')!r}): {exc}") from exc


def parse_dataset(data):
    """Parse an already-loaded dict/list into a list of :class:`ReviewInput`.

    Accepts either the ``{"reviews": [...]}`` envelope or a bare list of review
    records.
    """
    if isinstance(data, dict):
        if "reviews" not in data:
            raise DatasetError("dataset object must contain a 'reviews' key")
        records = data["reviews"]
    elif isinstance(data, list):
        records = data
    else:
        raise DatasetError(
            f"dataset must be a JSON object or list, got {type(data).__name__}"
        )

    if not isinstance(records, list):
        raise DatasetError("'reviews' must be a JSON array")

    return [_record_to_review(rec, i) for i, rec in enumerate(records)]


def load_reviews(path):
    """Load reviews from a JSON file at ``path``.

    Returns a list of :class:`ReviewInput`. Raises :class:`DatasetError` on a
    malformed file (with the file name and offending record in the message).
    """
    try:
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
    except FileNotFoundError as exc:
        raise DatasetError(f"dataset file not found: {path}") from exc
    except json.JSONDecodeError as exc:
        raise DatasetError(f"{path}: invalid JSON ({exc})") from exc
    try:
        return parse_dataset(data)
    except DatasetError as exc:
        raise DatasetError(f"{path}: {exc}") from exc


def dataset_name(path):
    """Best-effort human-readable name for a dataset file (falls back to stem)."""
    try:
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        if isinstance(data, dict) and isinstance(data.get("name"), str):
            return data["name"]
    except (OSError, json.JSONDecodeError):
        pass
    import os

    return os.path.splitext(os.path.basename(path))[0]
