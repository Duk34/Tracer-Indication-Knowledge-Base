from pathlib import Path

import pandas as pd
import pytest

from tikb.kg import target_table
from tikb.manual import apply_manual, clear_indications, merge_names

TESTS = Path(__file__).parent


def read(path: str) -> pd.DataFrame:
    # Same column types as in tikb/cli.py
    types = {"CID": "Int64", "Evidence Level": "Int64", "Year": "Int64", "Target gene_ID": str}
    return pd.read_csv(TESTS / path, dtype=types)


# CID is a number column, Radiopharm_ID a text column; both must keep their type.
@pytest.mark.parametrize(
    "column, file", [("CID", "manual_cid.csv"), ("Radiopharm_ID", "manual_radiopharm_ids.csv")]
)
def test_apply_manual(column, file, caplog):
    """Cases in both decision files:

    [18F]FDG       wrong ID is replaced in all rows of the tracer
    [11C]PIB       missing ID is filled in
    [11C]SB-13     empty Value removes the ID
    [123I]MIBG     no decision, stays as it is
    [68Ga]Unknown  not in the table: a warning, but no new row
    """
    df = apply_manual(read("data/manual_table.csv"), column, TESTS / "data" / file)
    expected = (TESTS / "exp_results" / file).read_text()
    assert df.to_csv(index=False) == expected

    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert len(warnings) == 1
    assert "[68Ga]Unknown" in warnings[0]


def test_merge_names(caplog):
    """Cases in data/manual_tracer_names.csv:

    2-[18F]Fluoro-2-Deoxy-D-Glucose  gets the name [18F]FDG and moves behind the [18F]FDG row
    [68Ga]Unknown                    not in the table: a warning, but no new row
    """
    df = merge_names(read("data/tracer_names_table.csv"), TESTS / "data/manual_tracer_names.csv")
    expected = (TESTS / "exp_results/manual_tracer_names.csv").read_text()
    assert df.to_csv(index=False) == expected

    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert len(warnings) == 1
    assert "[68Ga]Unknown" in warnings[0]


def test_merged_tracer_keeps_its_target():
    """kg-export reads the target from the first row of a tracer. The renamed row has none,
    so it must not come first."""
    df = merge_names(read("data/tracer_names_table.csv"), TESTS / "data/manual_tracer_names.csv")
    targets = target_table(df)
    assert list(targets.loc[targets["tracer_id"] == "[18F]FDG", "readout_id"]) == ["uniprot:P11166"]


def test_clear_indications(caplog):
    """Cases in data/manual_wrong_indications.csv:

    Capromab + Inflammatory bowel diseases  disease, evidence level and year are emptied; the
                                            row stays, so that the tracer is never lost
    Capromab + Stroke                       not in the table: a warning

    Capromab's other disease and the other tracer with the same disease stay as they are.
    """
    df = clear_indications(
        read("data/wrong_indications_table.csv"), TESTS / "data/manual_wrong_indications.csv"
    )
    expected = (TESTS / "exp_results/manual_wrong_indications.csv").read_text()
    assert df.to_csv(index=False) == expected

    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    assert len(warnings) == 1
    assert "Stroke" in warnings[0]
