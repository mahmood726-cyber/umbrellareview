"""Serialise an :class:`~umbrella.models.UmbrellaVerdict` to plain data.

Used by the CLI ``--json`` output and by the reproducible benchmark so the
whole verdict can be written to disk or diffed across runs.
"""
from dataclasses import asdict


def verdict_to_dict(verdict):
    """Convert an :class:`UmbrellaVerdict` (and its nested dataclasses) to a dict.

    ``dataclasses.asdict`` handles the whole tree recursively, including the
    list of AMSTAR results and the discordance factors.
    """
    return asdict(verdict)
