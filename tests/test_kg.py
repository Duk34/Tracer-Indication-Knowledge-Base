from pathlib import Path

import pandas as pd
import pytest

from tikb.kg import export, pair_targets

TESTS = Path(__file__).parent


@pytest.mark.parametrize("file", ["tracers.csv", "targets.csv", "indications.csv"])
def test_export(file, tmp_path):
    """Cases in data/kg_input.csv:

    [68Ga]Ga-PSMA-11  two rows for one MONDO ID: one tracer, one indication with the highest
                      evidence level, the earliest year and the links that are evidence
    [18F]FEPPA        two proteins, one gene: no gene link; no disease: no indication
    [11C]Cocaine      two proteins, two genes: paired by position
    [18F]αvβ6-BP      protein without gene; Greek letters are kept
    [99mTc]TcMDP      no target; "bone scan " gets the same disease_id as "Bone Scan"
    """
    # Same column types as in tikb/cli.py
    types = {"CID": "Int64", "Evidence Level": "Int64", "Year": "Int64", "Target gene_ID": str}
    export(pd.read_csv(TESTS / "data/kg_input.csv", dtype=types), tmp_path)
    assert (tmp_path / file).read_text() == (TESTS / "exp_results/kg" / file).read_text()


def test_unclear_pairs_are_reported(caplog):
    pair_targets("P30536;O76068", "706")
    assert "P30536;O76068" in caplog.text


def test_missing_genes_are_not_reported(caplog):
    pair_targets("Q9UKX5", None)
    assert caplog.text == ""
