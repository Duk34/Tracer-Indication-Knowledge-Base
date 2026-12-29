import pandas as pd
import pytest

from tikb.utils import merge_ids


@pytest.mark.parametrize(
    "values, expected",
    [
        (["P30874", "P23975"], "P30874;P23975"),
        (["P30874;P23975", "P23975;Q01959"], "P30874;P23975;Q01959"),  # duplicates across lists
        ([" P30874 ;; P23975;"], "P30874;P23975"),  # spaces and empty parts
        ([None, float("nan"), pd.NA, "P30874"], "P30874"),  # all kinds of missing values
        ([6529, "6530"], "6529;6530"),  # numbers from an ID column
    ],
)
def test_merge_ids(values, expected):
    assert merge_ids(*values) == expected


@pytest.mark.parametrize("values", [[], [None], [""], [" ; "]])
def test_merge_ids_without_any_id_is_missing(values):
    assert merge_ids(*values) is None
