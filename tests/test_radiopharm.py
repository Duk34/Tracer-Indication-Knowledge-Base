import json
from pathlib import Path

import httpx
import pandas as pd
import pytest

from tikb.enrich.radiopharm import data, diseases, ids

TESTS = Path(__file__).parent


def read(path: str) -> pd.DataFrame:
    # Same column types as in tikb/cli.py
    types = {"CID": "Int64", "Evidence Level": "Int64", "Year": "Int64", "Target gene_ID": str}
    return pd.read_csv(TESTS / path, dtype=types)


def expected(file: str) -> str:
    return (TESTS / "exp_results/radiopharm" / file).read_text()


@pytest.fixture(autouse=True)
def fake_api(monkeypatch):
    """Answer all requests from data/radiopharm_api.json, so the tests need no internet."""
    answers = json.loads((TESTS / "data/radiopharm_api.json").read_text())

    def answer(request: httpx.Request) -> httpx.Response:
        if request.method == "POST":
            keyword = json.loads(request.content)["keyword"]
            return httpx.Response(200, json={"result": answers.get(f"search/{keyword}", [])})
        key = request.url.path.removeprefix("/api/radiopharm/")
        return httpx.Response(200, json=answers[key]) if key in answers else httpx.Response(404)

    for module in (ids, data, diseases):
        monkeypatch.setattr(
            module, "new_client", lambda: httpx.Client(transport=httpx.MockTransport(answer))
        )


# --- Whole steps: table in, table out ---


def test_add_radiopharm_ids():
    """Cases in data/radiopharm_search.csv:

    [68Ga]Ga-PSMA-11  one hit has the same name, another the same CID: the CID wins
    [123I]MIBG        found by a synonym; the 131I hit has the same name, but is another drug
    [11C]SB-13        only similar names: no ID, but candidates, the most similar first
    [111In]In-RM2     no hit at all: one candidate row without candidate
    """
    df, candidates = ids.add_radiopharm_ids(read("data/radiopharm_search.csv"))
    assert df.to_csv(index=False) == expected("ids.csv")
    assert candidates.to_csv(index=False) == expected("candidates.csv")


def test_add_radiopharm_data():
    """Cases in data/radiopharm_table.csv:

    [68Ga]Ga-PSMA-11  new synonyms, targets and links are added to the existing ones
    [123I]MIBG        RadioPharm knows no target
    [11C]SB-13        no RadioPharm ID: only the spelling of Type changes
    [18F]Offline      RadioPharm does not answer: the row is kept
    """
    df = data.add_radiopharm_data(read("data/radiopharm_table.csv"))
    assert df.to_csv(index=False) == expected("data.csv")


def test_expand_diseases():
    """Cases in data/radiopharm_table.csv:

    [68Ga]Ga-PSMA-11  one row per disease and evidence level; phase 1 and 2 are the same level;
                      earliest year of all references, also if the disease is listed twice;
                      the FDA search page is no evidence
    [123I]MIBG        a year that is already in the table stays
    [11C]SB-13        no RadioPharm ID: the row is kept
    [18F]Offline      RadioPharm does not answer: the row is kept
    """
    df = diseases.expand_diseases(read("data/radiopharm_table.csv"))
    assert df.to_csv(index=False) == expected("diseases.csv")


# --- Small functions ---


@pytest.mark.parametrize(
    "phase, level",
    [
        # All phases that RadioPharm uses for our tracers
        ("Approval", 4),
        ("Phase 4", 3),
        ("Phase 3", 3),
        ("Phase 2/3", 2),
        ("Phase 2", 2),
        ("Phase 1/2", 2),
        ("Phase 1", 2),
        ("Preclinical", 1),
        ("Clinical Trial", None),
        # Roman numerals
        ("Phase I", 2),
        ("Phase II", 2),
        ("Phase II/III", 2),
        ("Phase III", 3),
        ("Phase IV", 3),
        # Missing
        (None, None),
    ],
)
def test_map_evidence_level(phase, level):
    assert diseases.map_evidence_level(phase) == level


@pytest.mark.parametrize(
    "name", ["[68Ga]Ga-DOTA-5G", "[68Ga]Ga DOTA-5G", "68Ga-DOTA-5G", "(68)Ga-DOTA-5G", "DOTA-5G Ga-68"]
)  # fmt: skip
def test_normalize_makes_names_comparable(name):
    assert ids.normalize(name, "68Ga") == "dota5g"


@pytest.mark.parametrize(
    "tracer, nuclide, core",
    [
        ("[68Ga]Ga-DOTA-5G", "68Ga", "DOTA-5G"),
        ("[99mTc]TcMDP", "99mTc", "MDP"),  # element without a dash
        ("[18F]FDG", "18F", "FDG"),  # this F belongs to the name
    ],
)
def test_core_name(tracer, nuclide, core):
    assert ids.core_name(tracer, nuclide) == core


def test_short_names_are_too_unsure():
    hits = [{"drug_id": "RP1", "drug_name": "11C-K2"}]
    assert ids.find_same_name(["[11C]K-2"], hits, "11C") is None


@pytest.mark.parametrize(
    "drug_type, expected_type",
    [
        ("Compound-based RP", "small molecule"),
        ("Element-based RP", "small molecule"),
        ("Peptide-based RP", "peptide"),
        ("Antibody-based RP", "antibody"),
        ("something else", None),
    ],
)
def test_normalize_type(drug_type, expected_type):
    assert data.normalize_type(drug_type) == expected_type
