"""Enumerate donor splits (PREREG.md section 3.3)."""

from __future__ import annotations

import itertools
from collections.abc import Iterable

Split = tuple[tuple[str, ...], tuple[str, ...]]


def enumerate_splits(donors: Iterable[str]) -> list[Split]:
    """All unique half-vs-half splits of the donors, as (group A, group B).

    Donors are sorted by ID string. Group A always contains the first donor, so
    a split and its mirror image are produced once. Splits are in
    itertools.combinations order of group A's other members; a split's position
    in the returned list is its split id.
    """
    ordered = sorted(donors)
    first, rest = ordered[0], ordered[1:]
    splits = []
    for others in itertools.combinations(rest, len(ordered) // 2 - 1):
        group_a = (first, *others)
        group_b = tuple(d for d in ordered if d not in group_a)
        splits.append((group_a, group_b))
    return splits
