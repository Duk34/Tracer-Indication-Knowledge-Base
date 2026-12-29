from pathlib import Path

import pandas as pd

from tikb.duplicates import merge_duplicates

TESTS = Path(__file__).parent


def read(path: str) -> pd.DataFrame:
    # Same column types as in tikb/cli.py
    types = {"CID": "Int64", "Evidence Level": "Int64", "Year": "Int64", "Target gene_ID": str}
    return pd.read_csv(TESTS / path, dtype=types)


def test_merge_duplicates():
    """Cases in data/duplicates.csv:

    [18F]FDG    "Stroke" and "stroke" are merged: all synonyms and links, highest evidence
                level, earliest year, and the CID that only one row has. "Glioma" stays.
    [11C]PIB    same disease, but only one row has a target: both rows stay
    [123I]MIBG  no disease in both rows: merged, not lost
    """
    merged = merge_duplicates(read("data/duplicates.csv"))
    expected = (TESTS / "exp_results/duplicates.csv").read_text()
    assert merged.to_csv(index=False) == expected


def test_different_values_are_reported(caplog):
    merge_duplicates(read("data/duplicates.csv"))
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert len(warnings) == 1  # only [123I]MIBG has two different CIDs
    assert "mibg" in warnings[0].lower() and "CID" in warnings[0]
