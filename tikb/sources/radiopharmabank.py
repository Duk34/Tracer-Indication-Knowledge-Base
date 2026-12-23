"""Turn the CSV exports of RadiopharmaBank into our curation scheme.

Source: http://www.radiopharmabank.com/upload-download
"""

import logging
import re
from pathlib import Path

import pandas as pd

from tikb.nuclides import find_nuclide, normalize_name
from tikb.schema import COLUMNS
from tikb.utils import merge_ids

log = logging.getLogger(__name__)

# Clinical phase -> evidence level (4 = approved ... 1 = preclinical).
EVIDENCE_LEVELS = {
    "Preclinical": 1,
    "Preclinica": 1,  # typo in the source
    "Phase 0 (IIT)": 2,
    "Phase I": 2,
    "Phase I/II": 2,
    "Phase II": 2,
    "Phase III": 3,
    "approved": 4,
}
TYPES = {"small molecules": "small molecule", "peptides": "peptide", "antibody": "antibody"}
MODALITIES = {"PET imaging": "PET", "SPECT imaging": "SPECT"}


def read_tables(folder: str) -> dict[str, pd.DataFrame]:
    """Read the raw files. All list the same tracers in the same order, so row i is one entry.

    Do not join them on "Number": it is not unique (one row per target).
    """
    files = {
        "tracer": "general_information_of_TRP",
        "reference": "reference_information_of_TRP",
        "target": "general_information_of_target",
        "nuclide": "general_information_of_radionuclide",
        "ligand": "general_information_of_ligand",
        "clinical": "biological_activity_of_clinical_trail",
    }
    tables = {key: pd.read_csv(Path(folder) / f"{name}.csv") for key, name in files.items()}
    numbers = tables["tracer"]["Number"]
    for key, table in tables.items():
        if not table["Number"].equals(numbers):
            raise ValueError(f"{files[key]}.csv does not list the same tracers in the same order")
    return tables


def get_nuclide(name: str, listed: str) -> str:
    """The nuclide in the name wins, because the listed one is wrong for a few tracers."""
    found = find_nuclide(name)
    if found and found != listed:
        log.warning("%s: RadiopharmaBank lists %s, using %s from the name", name, listed, found)
    return found or listed


def get_synonyms(tracer_id: str, name: str, synonyms: object) -> str | None:
    """Original name (if we changed it) and synonyms, without the Tracer_ID itself."""
    values = [name]
    if pd.notna(synonyms):
        # Split at ", " only: a comma without space belongs to a chemical name.
        values += re.split(r";|, ", synonyms)
    # Chinese text is a remark of the curators, not a name.
    keep = [v for v in values if v.strip() != tracer_id and not re.search(r"[\u4e00-\u9fff]", v)]
    return merge_ids(*keep)


def correct_targets(targets: pd.Series, path: str) -> pd.Series:
    """Replace wrong UniProt IDs, and separate several IDs with ";" (the source uses ",").

    `path` is a CSV with the columns Listed_ID, Value (the right ID) and Note (why).
    """
    decisions = pd.read_csv(path)
    corrections = dict(zip(decisions["Listed_ID"], decisions["Value"]))
    ids = targets.str.split(",").explode().str.strip()
    for listed, right in corrections.items():
        log.info("Target %s -> %s: %d entries", listed, right, (ids == listed).sum())
    return ids.replace(corrections).groupby(level=0).agg(lambda parts: merge_ids(*parts))


def map_values(values: pd.Series, mapping: dict) -> pd.Series:
    """Translate values with mapping; report the ones it does not know."""
    result = values.map(mapping)
    unknown = values[result.isna() & values.notna()]
    for value, count in unknown.value_counts().items():
        log.warning("%s: no value for %r (%d rows), left empty", values.name, value, count)
    return result


def build_table(folder: str, target_corrections: str) -> pd.DataFrame:
    """One row per RadiopharmaBank entry (tracer, target, indication and paper)."""
    tables = read_tables(folder)
    tracer = tables["tracer"]
    names = tracer["TRP Name"].str.split().str.join(" ")  # also removes line breaks
    listed = tables["nuclide"]["Radioisotope Name"]
    nuclides = [get_nuclide(name, nuclide) for name, nuclide in zip(names, listed)]
    ids = [normalize_name(name, nuclide) for name, nuclide in zip(names, nuclides)]

    df = pd.DataFrame(
        {
            "Tracer_ID": ids,
            "Synonyms": map(get_synonyms, ids, names, tracer["TRP Synonyms"]),
            "Type": map_values(tables["ligand"]["Ligand Types"], TYPES),
            "Modality": map_values(tracer["Diagnostic Functions"], MODALITIES),
            "Radionuclide_ID": nuclides,
            "Evidence Level": map_values(tables["clinical"]["Phases"], EVIDENCE_LEVELS).astype("Int64"),
            "Target protein_ID": correct_targets(
                tables["target"]["UniprotKB Entry"], target_corrections
            ),
            "Disease name": tracer["Specific Indication"].str.strip(),
            "Source (URL)": tables["reference"]["DOI"].str.strip(),
            "Year": tables["reference"]["Ref"].str.extract(r"\b((?:19|20)\d\d)\b", expand=False).astype("Int64"),
        }
    )
    imaging = tracer["Functions"] != "Therapy"  # our knowledge base is about imaging
    log.info("Left out %d entries that are only used for therapy", (~imaging).sum())
    return df[imaging].reindex(columns=COLUMNS)
