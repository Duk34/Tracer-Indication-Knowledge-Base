"""Step: add the RadioPharm ID (RP...) of each tracer.

A search hit is only used if its radionuclide is ours and
1. RadioPharm stores the same PubChem CID for it, or else
2. its name is the same as the tracer name or one of its synonyms.
Otherwise the ID stays empty: better empty than the ID of another drug.

The CID comes first: for DOTA-TATE, DOTA-TOC and PSMA-11 the exact name leads to a
research entry with one indication, the CID to the approved drug with more.
"""

import logging
import re

import httpx
import pandas as pd

from tikb.enrich.radiopharm.client import DRUG_INFO_URL, get_json, new_client, search

log = logging.getLogger(__name__)

GREEK_TO_LATIN = str.maketrans("αβγδ", "abgd")


def normalize(name: str, radionuclide: str) -> str:
    """Name without radionuclide, spaces and punctuation, to compare names.

    "[68Ga]Ga-DOTA-5G", "[68Ga]Ga DOTA-5G" and "DOTA-5G Ga-68" all become "dota5g".
    """
    mass, element = re.fullmatch(r"(\d+m?)([A-Za-z]+)", radionuclide).groups()
    number, meta = mass.rstrip("m"), mass[len(mass.rstrip("m")):]
    element = element.lower()
    nuclide = (
        rf"(?<![0-9])\(?{number}\)?{meta}\s*-?\s*{element}(?![a-z])"  # 18F, (68)Ga, 99mTc
        rf"|(?<![a-z]){element}\s*-?\s*{number}{meta}(?![0-9])"  # F-18, Tc-99m, In 111
    )
    text = str(name).lower().translate(GREEK_TO_LATIN)
    text = re.sub(rf"[\[\(]?\s*(?:{nuclide})\s*[\]\)]?", " ", text)
    text = re.sub(rf"^\W*{element}(?=[\s-])", " ", text)  # "Ga-" left from "[68Ga]Ga-..."
    return re.sub(r"[^a-z0-9]", "", text)


def core_name(tracer_name: str, radionuclide: str) -> str:
    """Tracer name without the leading nuclide: "[68Ga]Ga-DOTA-5G" -> "DOTA-5G".

    The RadioPharm search often finds a drug only by this name ("Flotufolastat").
    """
    element = re.sub(r"^\d+m?", "", radionuclide)
    core = re.sub(rf"^\[{re.escape(radionuclide)}\]-?", "", tracer_name)
    return re.sub(rf"^{element}-", "", core)


def find_same_name(names: list[str], hits: list[dict], radionuclide: str) -> dict | None:
    """First hit whose name is the same as one of names (tracer name first, then synonyms)."""
    hits_by_name = {}
    for hit in hits:
        hits_by_name.setdefault(normalize(hit.get("drug_name") or "", radionuclide), hit)
    for name in names:
        key = normalize(name, radionuclide)
        if len(key) >= 3 and key in hits_by_name:  # "k2" is too short to be sure
            return hits_by_name[key]
    return None


def drug_cid(client: httpx.Client, drug_id: str) -> str:
    """PubChem CID that RadioPharm stores for a drug, "" if none."""
    info = get_json(client, f"{DRUG_INFO_URL}/{drug_id}") or {}
    return str((info.get("general_info") or {}).get("cid") or "").strip()


def find_same_cid(cid: str, hits: list[dict], client: httpx.Client) -> dict | None:
    """First hit for which RadioPharm stores our CID (one request per hit).

    The search itself does not find CIDs, so each hit of the name search is checked.
    """
    if not cid:
        return None
    for hit in hits:
        if drug_cid(client, hit["drug_id"]) == cid:
            return hit
    return None


def fetch_radiopharm_id(
    tracer_name: str, radionuclide: str, cid: str, synonyms: list[str], client: httpx.Client
) -> str | None:
    """Search RadioPharm for the tracer: the hit with the same CID, else the one with the same name."""
    hits = {}
    for keyword in dict.fromkeys([tracer_name, core_name(tracer_name, radionuclide)]):
        # Check the nuclide of each hit: a search for "[11C]SB-13" returns 125 hits,
        # and "[123I]MIBG" can return 124I- or 131I-MIBG.
        for hit in search(client, keyword):
            if hit.get("nuclide_name") == radionuclide and hit.get("drug_id"):
                hits.setdefault(hit["drug_id"], hit)
    hits = list(hits.values())

    match, reason = find_same_cid(cid, hits, client), "same CID"
    if not match:
        match, reason = find_same_name([tracer_name, *synonyms], hits, radionuclide), "same name"
    if match:
        log.info(
            "Radiopharm ID for %s: %s (%s, %s)",
            tracer_name, match["drug_id"], match["drug_name"], reason,
        )
        return match["drug_id"]
    log.info("Radiopharm ID for %s: none with the same CID or name", tracer_name)
    return None


def split_synonyms(value) -> list[str]:
    """Synonyms are one text, separated by semicolons."""
    if pd.isna(value):
        return []
    return [s.strip() for s in str(value).split(";") if s.strip()]


def add_radiopharm_ids(df: pd.DataFrame) -> pd.DataFrame:
    """Add the column Radiopharm_ID."""
    synonyms = df["Synonyms"] if "Synonyms" in df else [None] * len(df)
    cids = df["CID"] if "CID" in df else [None] * len(df)
    ids = {}
    with new_client() as client:
        for tracer, nuclide, cid, syns in zip(df["Tracer_ID"], df["Radionuclide_ID"], cids, synonyms):
            cid = "" if pd.isna(cid) else str(int(cid))
            ids[tracer] = fetch_radiopharm_id(tracer, nuclide, cid, split_synonyms(syns), client)
    df["Radiopharm_ID"] = df["Tracer_ID"].map(ids)
    return df
