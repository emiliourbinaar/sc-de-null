"""Split enumeration as specified in PREREG.md section 3.3."""

import itertools
import random

from scdenull.splits import enumerate_splits

# The real donor IDs. Sorted as strings, "patient_107" comes after "patient_1039".
DONORS = [
    "patient_101",
    "patient_1015",
    "patient_1016",
    "patient_1039",
    "patient_107",
    "patient_1244",
    "patient_1256",
    "patient_1488",
]


def test_eight_donors_give_exactly_35_splits():
    assert len(enumerate_splits(DONORS)) == 35


def test_no_split_equals_another_or_its_mirror():
    splits = enumerate_splits(DONORS)
    # An unordered pair of groups is the same for a split and its mirror image.
    unordered = {frozenset([frozenset(a), frozenset(b)]) for a, b in splits}
    assert len(unordered) == 35


def test_every_donor_is_in_exactly_one_group_of_each_split():
    for a, b in enumerate_splits(DONORS):
        assert len(a) == 4 and len(b) == 4
        assert sorted(a + b) == sorted(DONORS)


def test_order_follows_prereg_3_3():
    splits = enumerate_splits(DONORS)
    first, rest = sorted(DONORS)[0], sorted(DONORS)[1:]
    expected_a = [(first, *others) for others in itertools.combinations(rest, 3)]
    assert [a for a, _ in splits] == expected_a
    # Spot checks written out by hand.
    assert splits[0] == (
        ("patient_101", "patient_1015", "patient_1016", "patient_1039"),
        ("patient_107", "patient_1244", "patient_1256", "patient_1488"),
    )
    assert splits[1][0] == ("patient_101", "patient_1015", "patient_1016", "patient_107")
    assert splits[34] == (
        ("patient_101", "patient_1244", "patient_1256", "patient_1488"),
        ("patient_1015", "patient_1016", "patient_1039", "patient_107"),
    )


def test_result_does_not_depend_on_input_order():
    shuffled = DONORS.copy()
    random.Random(0).shuffle(shuffled)
    assert enumerate_splits(shuffled) == enumerate_splits(DONORS)


def test_four_donors_by_hand():
    assert enumerate_splits(["d", "b", "a", "c"]) == [
        (("a", "b"), ("c", "d")),
        (("a", "c"), ("b", "d")),
        (("a", "d"), ("b", "c")),
    ]
