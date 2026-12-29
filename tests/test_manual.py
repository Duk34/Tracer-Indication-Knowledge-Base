from pathlib import Path

import pandas as pd
import pytest

from tikb.manual import apply_manual

TESTS = Path(__file__).parent


def read(path: str) -> pd.DataFrame:
    return pd.read_csv(TESTS / path, dtype={"CID": "Int64"})  # same type as in tikb/cli.py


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
