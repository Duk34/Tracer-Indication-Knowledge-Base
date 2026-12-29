import pytest

from tikb.nuclides import (
    NUCLIDES,
    PET,
    SPECT,
    find_nuclide,
    get_modality,
    has_ligand,
    normalize_name,
)


# The core promise: however a source spells a tracer, we get the same Tracer_ID.
@pytest.mark.parametrize(
    "name",
    [
        "[18F]FDG",
        "18F-FDG",
        "(18)F-FDG",
        "[(18)F]FDG",
        "[^18F]FDG",
        "<sup>18</sup>F-FDG",
        "¹⁸F-FDG",
        "18F‑FDG",  # non-breaking hyphen
        "F-18 FDG",
        "fluorine-18 FDG",
        "18F-labeled FDG",
    ],
)
def test_spellings_of_fdg(name):
    assert find_nuclide(name) == "18F"
    assert normalize_name(name, "18F") == "[18F]FDG"


# 99mTc is harder: the "m" can be in many places.
@pytest.mark.parametrize(
    "name",
    [
        "99mTc-MIBI",
        "Tc-99m MIBI",
        "TC-99m MIBI",
        "99Tcm-MIBI",
        "(99m)Tc-MIBI",
        "(99)mTc-MIBI",
        "99Tc(m)-MIBI",
        "(99)Tc(m)-MIBI",
        "technetium-99m MIBI",
    ],
)
def test_spellings_of_technetium(name):
    assert find_nuclide(name) == "99mTc"
    assert normalize_name(name, "99mTc") == "[99mTc]MIBI"


@pytest.mark.parametrize(
    "name, nuclide",
    [
        ("201TI-chloride", "201Tl"),  # typo: capital I instead of l
        ("N-13 ammonia", "13N"),
        ("11C-PIB and 18F-FDG", "11C"),  # the first nuclide wins
    ],
)
def test_find_nuclide(name, nuclide):
    assert find_nuclide(name) == nuclide


@pytest.mark.parametrize(
    "name",
    [
        None,
        float("nan"),
        "",
        "FDG",
        "Tyr(4)-BN",  # position in the ligand, not a mass number
        "n-13 foo",  # position in a chemical name, not nitrogen-13
        "118F",  # 18F is only a part of the number
    ],
)
def test_find_nuclide_finds_nothing(name):
    assert find_nuclide(name) is None


@pytest.mark.parametrize(
    "name, nuclide, expected",
    [
        ("2-[18F]F-A85380", "18F", "2-[18F]F-A85380"),  # label position belongs to the name
        ("[68Ga]Ga-PSMA-11", "68Ga", "[68Ga]Ga-PSMA-11"),  # already correct
        ("[111In-DOTA]MG11", "111In", "[111In]DOTA-MG11"),  # chelator inside the brackets
        ("[123I](S)-IBZM", "123I", "[123I](S)-IBZM"),  # brackets of the ligand stay
        ("99mTc-Tyr(4)-BN", "99mTc", "[99mTc]Tyr(4)-BN"),
        ("111Indium-DTPA", "111In", "[111In]DTPA"),  # not "[111In]dium-DTPA"
        ("111In", "111In", "111In"),  # no ligand, nothing to write
    ],
)
def test_normalize_name(name, nuclide, expected):
    assert normalize_name(name, nuclide) == expected


@pytest.mark.parametrize(
    "name, nuclide, expected",
    [
        ("18F-FDG", "18F", True),
        ("111In", "111In", False),
        ("[18F]3", "18F", False),  # compound number of a paper
        ("[11C]5a", "11C", False),
    ],
)
def test_has_ligand(name, nuclide, expected):
    assert has_ligand(name, nuclide) is expected


@pytest.mark.parametrize("nuclide, expected", [("18F", "PET"), ("99mTc", "SPECT"), ("90Y", None)])
def test_get_modality(nuclide, expected):
    assert get_modality(nuclide) == expected


def test_modality_lists_fit_together():
    assert not PET & SPECT
    assert PET | SPECT <= NUCLIDES.keys()  # a typo here would never match a tracer
