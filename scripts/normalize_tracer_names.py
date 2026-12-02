"""This script normalizes the entries of the column "Tracer_Name" of a csv file so that they start with
[Radionuclide_ID]ligand, where radionuclide_ID is taken from the column "Radionuclide_ID" of the same row.

Examples (radionuclide_ID = 13C):
    [13C]ligand      -> stays as it is
    (13C)ligand      -> [13C]ligand
    [(13C)]ligand    -> [13C]ligand
    ([13]C)ligand    -> [13C]ligand
    13-C ligand      -> [13C]ligand
    (13)-C-ligand    -> [13C]ligand
    C-13 ligand      -> [13C]ligand
    carbon-13 ligand -> [13C]ligand

If the name was changed, the new name is appended to the column "Synonyms" (separated by SYNONYM_SEP,
duplicates are not added twice). Rows whose Tracer_Name does not START with a notation of their
radionuclide_ID are not touched (the ID is not searched in the middle of the name). The name is
overwritten with the new name; use --keep-old-name to additionally append the old name to Synonyms.

Use it like this:
python normalize_tracer_names.py -i input.csv -o output.csv

eg. python normalize_tracer_names.py -i imageable_genome_mapped_radionuclides.csv -o imageable_genome_normalized.csv"""

import argparse
import re
from pathlib import Path

import pandas as pd

try:
    from .config import *
except ImportError:
    from config import *

RADIONUCLIDES = {
    "3H": "tritium","11C": "carbon", "14C": "carbon", "13N": "nitrogen", "15O": "oxygen", "18F": "fluorine",
    "32P": "phosphorus", "43Sc": "scandium", "44Sc": "scandium", "47Sc": "scandium",
    "45Ti": "titanium", "51Cr": "chromium", "52Mn": "manganese",
    "55Co": "cobalt", "57Co": "cobalt", "58Co": "cobalt",
    "60Cu": "copper", "61Cu": "copper", "62Cu": "copper", "64Cu": "copper", "67Cu": "copper",
    "66Ga": "gallium", "67Ga": "gallium", "68Ga": "gallium",
    "72As": "arsenic", "74As": "arsenic",
    "75Br": "bromine", "76Br": "bromine", "77Br": "bromine",
    "81mKr": "krypton", "82Rb": "rubidium",
    "86Y": "yttrium", "90Y": "yttrium", "89Sr": "strontium", "89Zr": "zirconium",
    "94mTc": "technetium", "99mTc": "technetium", "103Pd": "palladium",
    "111In": "indium", "117mSn": "tin",
    "123I": "iodine", "124I": "iodine", "125I": "iodine", "131I": "iodine",
    "133Xe": "xenon", "134Ce": "cerium", "140La": "lanthanum",
    "149Tb": "terbium", "152Tb": "terbium", "155Tb": "terbium", "161Tb": "terbium",
    "153Sm": "samarium", "166Ho": "holmium", "169Er": "erbium", "177Lu": "lutetium",
    "186Re": "rhenium", "188Re": "rhenium", "192Ir": "iridium", "198Au": "gold",
    "201Tl": "thallium", "203Pb": "lead", "212Pb": "lead", "211At": "astatine",
    "213Bi": "bismuth", "223Ra": "radium", "224Ra": "radium",
    "225Ac": "actinium", "227Th": "thorium",
}

RADIONUCLIDE_ID_COL = "Radionuclide_ID"
TRACER_NAME_COL = "Tracer_Name"
SYNONYMS_COL = "Synonyms"
SYNONYM_SEP = "; "

SUPERSCRIPTS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")


def build_pattern(nuclide: str, name: str) -> re.Pattern:
    """Regex matching the different notations of one radionuclide."""
    mass, meta, symbol = re.fullmatch(r"(\d+)(m?)([A-Z][a-z]?)", nuclide).groups()
    num = f"{mass}{meta}"
    # common typo: lowercase "l" written as capital "I" (201TI -> 201Tl)
    symbol_cs = symbol.replace("l", "[lI]")
    # two-letter symbols may be written in any case (TC-99m, tc-99m);
    # one-letter symbols stay case-sensitive to avoid false hits like "c-11" or "n-13"
    sym_ci = f"(?i:{symbol_cs})" if len(symbol) == 2 else symbol_cs
    return re.compile(
        rf"(?<!\d){num}{symbol_cs}"                           # 18F, 99mTc, 201Tl, 201TI
        rf"|(?<![A-Za-z]){sym_ci}-?{num}(?!\d)"               # F-18, Tc-99m, TC-99m, TI-201
        rf"|(?<![A-Za-z])(?i:{name})[\s-]?{num}(?!\d)"        # fluorine-18, technetium 99m
        rf"|(?<![\d.]){num}-{symbol_cs}(?![A-Za-z])"          # 201-Tl, 99m-Tc, 18-F
    )


PATTERNS = {nuclide: build_pattern(nuclide, name) for nuclide, name in RADIONUCLIDES.items()}


def clean_text(text: str) -> str:
    """Bring the different spellings of the isotope notation into a common form (brackets are kept)."""
    text = text.replace("\xa0", " ")                      # non-breaking space -> space
    text = re.sub(r"[‐‑‒–—−]", "-", text)                 # unicode hyphens/dashes -> "-"
    text = text.translate(SUPERSCRIPTS)                   # ¹⁸F -> 18F
    text = re.sub(r"</?sup>", "", text, flags=re.IGNORECASE)  # <sup>18</sup>F -> 18F
    # (18)F, (11) C, (99)mTc -> 18F, 11C, 99mTc
    text = re.sub(r"\((\d+)(m?)\)\s*(?:(m)\s*)?(?=[A-Z][a-z]?(?![a-z]))", r"\1\2\3", text)
    # space inside square brackets: [11 C], [99m Tc] -> [11C], [99mTc]
    text = re.sub(r"\[(\d+m?)\s+([A-Z][a-z]?)\]", r"[\1\2]", text)
    # metastable "m" after the element symbol: 99Tc(m), 99Tc[m], 99Tcm -> 99mTc
    text = re.sub(r"(\d+)([A-Z][a-z]?)(?:[(\[]m[)\]]|m(?![A-Za-z]))", r"\1m\2", text)
    # ([13]C) -> (13C) and (13)-C -> 13-C
    text = re.sub(r"\[(\d+m?)\]\s*(?=[A-Z])", r"\1", text)
    text = re.sub(r"\((\d+m?)\)\s*-\s*(?=[A-Z])", r"\1-", text)
    return text.replace("^", "")                          # [^18F] -> [18F]; other brackets stay


def normalize_name(radionuclide_ids, tracer_name):
    """Return the normalized name, or None if the name does not start with a notation of the radionuclide."""
    if pd.isna(radionuclide_ids) or pd.isna(tracer_name):
        return None
    text = clean_text(tracer_name).strip().lstrip(" ([{")     # drop opening brackets: [ ( [( ([
    for rid in re.split(r"[;,|]", radionuclide_ids):
        rid = rid.strip()
        pattern = PATTERNS.get(rid)
        if pattern is None:
            continue
        m = pattern.match(text)                                # match = only at the start of the name
        if m:
            ligand = text[m.end():].lstrip(" -])}").strip()    # drop closing brackets / dashes / spaces
            if ligand:
                return f"[{rid}]{ligand}"
    return None


def append_synonym(synonyms, new_entry: str) -> str:
    """Append new_entry to the synonyms string unless it is already contained."""
    if pd.isna(synonyms) or not synonyms.strip():
        return new_entry
    existing = [s.strip() for s in synonyms.split(SYNONYM_SEP.strip())]
    if new_entry in existing:
        return synonyms
    return f"{synonyms.rstrip()}{SYNONYM_SEP}{new_entry}"


def normalize_rows(df: pd.DataFrame, keep_old_name: bool = False) -> pd.DataFrame:
    """Normalize Tracer_Name and append the new name to Synonyms. No other values are changed."""
    df = df.copy()
    changed = 0
    already_normalized = 0
    unmatched = 0
    unknown_ids = set()
    for idx in df.index:
        ids = df.at[idx, RADIONUCLIDE_ID_COL]
        old_name = df.at[idx, TRACER_NAME_COL]
        if pd.notna(ids):
            unknown_ids.update(
                i.strip() for i in re.split(r"[;,|]", ids) if i.strip() and i.strip() not in PATTERNS
            )
        new_name = normalize_name(ids, old_name)
        if new_name is None:
            unmatched += 1
            continue
        if new_name == old_name.strip():
            already_normalized += 1
            continue  # already in the correct format
        if keep_old_name:
            df.at[idx, SYNONYMS_COL] = append_synonym(df.at[idx, SYNONYMS_COL], old_name.strip())
        df.at[idx, TRACER_NAME_COL] = new_name
        df.at[idx, SYNONYMS_COL] = append_synonym(df.at[idx, SYNONYMS_COL], new_name)
        changed += 1

    print(f"Changed {changed} of {len(df)} rows.")
    print(f"{unmatched} rows were left unchanged (no radionuclide notation at the start of Tracer_Name, "
          f"empty values or unknown ID).")
    print(f"{already_normalized} rows were already in the correct format.")
    if unknown_ids:
        print(f"IDs not in RADIONUCLIDES (skipped): {sorted(unknown_ids)}")
    return df


def resolve_path(p: Path, default_dir: Path) -> Path:
    """Resolve bare filenames against default_dir; keep paths with directories as given."""
    p = Path(p)
    if p.parent == Path("."):
        return Path(default_dir) / p
    return p


def main():
    parser = argparse.ArgumentParser(
        description="Normalize Tracer_Name to [radionuclide_ID]ligand and append the new name to Synonyms."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        required=True,
        help="Input CSV file. A bare filename is looked up in data/intermediate",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Output CSV file. A bare filename is written to data/intermediate",
    )
    parser.add_argument(
        "--keep-old-name",
        action="store_true",
        help="Also append the old Tracer_Name to Synonyms when it is changed.",
    )
    args = parser.parse_args()

    input_path = resolve_path(args.input, DATA_INTERMEDIATE_PATH)
    output_path = resolve_path(args.output, DATA_INTERMEDIATE_PATH)

    if not input_path.is_file():
        parser.error(f"Input file not found: {input_path}")

    df = pd.read_csv(input_path, dtype="string")
    for col in (RADIONUCLIDE_ID_COL, TRACER_NAME_COL):
        if col not in df.columns:
            parser.error(f'Column "{col}" not found in {input_path}')
    if SYNONYMS_COL not in df.columns:
        df[SYNONYMS_COL] = pd.NA

    print("Normalizing Tracer_Name to [radionuclide_ID]ligand and appending new names to Synonyms...")
    result = normalize_rows(df, keep_old_name=args.keep_old_name)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_path, index=False)
    print(f"Saved: {output_path}")


if __name__ == "__main__":
    main()