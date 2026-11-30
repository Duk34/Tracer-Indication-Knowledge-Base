'''This script can be applied on every csv file that contains a column named "Synonyms" with tracer names separated by ";".
It extracts the radionuclide from the synonyms and stores it in the column "Radionuclide_ID".
The synonyms are checked from left to right: the first radionuclide found is used, so if the first
synonym contains no radionuclide, the second synonym is checked, and so on.
Recognized notations are e.g. [18F]FDG, 18F-FDG, 99mTc-sestamibi, Al18F, F-18, Tc-99m, (18)F, <sup>18</sup>F
and spelled-out names like fluorine-18. Only radionuclides listed in RADIONUCLIDES are recognized.

Use it like this:
python get_radionuclides_from_synonyms.py input.csv [output.csv] [overwrite|fill-missing]
python get_radionuclides_from_synonyms.py input.csv [overwrite|fill-missing]

A filename is looked up in data/intermediate. Without an output argument,
<input name>_mapped_radionuclides.csv is written next to the input.
Mode "fill-missing" (default) only fills empty cells and keeps existing values,
mode "overwrite" replaces the values in the target column.
The mode can also be given directly after the input file, without an output name.

eg. python get_radionuclides_from_synonyms.py imageable_genome_mapped_uniprot.csv imageable_genome_mapped_radionuclides.csv fill-missing
eg. python get_radionuclides_from_synonyms.py imageable_genome_mapped_uniprot.csv overwrite'''


import argparse
import re
from pathlib import Path

import pandas as pd

try:
    from .config import *
except ImportError:
    from config import *


MODES = ["overwrite", "fill-missing"]

# radionuclide (mass number + optional "m" for metastable + element symbol) -> element name
# probably we need some more radionuclides here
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
    """Bring the different spellings of the isotope notation into a common form."""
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
    return re.sub(r"[\[\]()^]", " ", text)                # [18F]FDG -> " 18F FDG "


def find_radionuclide(text: str):
    """Return the radionuclide that occurs first in the text, or None."""
    text = clean_text(text)
    best = None
    for nuclide, pattern in PATTERNS.items():
        match = pattern.search(text)
        if match and (best is None or match.start() < best[0]):
            best = (match.start(), nuclide)
    return best[1] if best else None


def extract_from_synonyms(synonyms):
    """Check the synonyms from left to right and return the first radionuclide found."""
    if pd.isna(synonyms):
        return pd.NA
    for synonym in str(synonyms).split(";"):
        nuclide = find_radionuclide(synonym)
        if nuclide:
            return nuclide
    return pd.NA


def assign_column(df: pd.DataFrame, col: str, values: pd.Series, mode: str) -> None:
    """overwrite: replace the column; fill-missing: only fill empty cells."""
    values = values.astype("string")
    if mode == "overwrite" or col not in df.columns:
        df[col] = values
        return
    existing = df[col].astype("string")
    df[col] = existing.where(existing.str.strip().fillna("") != "", values)


def map_radionuclides(curation_df: pd.DataFrame, mode: str = "fill-missing") -> pd.DataFrame:
    print("Extracting radionuclides from synonyms...")
    radionuclides = curation_df["Synonyms"].map(extract_from_synonyms)

    n_found = radionuclides.notna().sum()
    print(f"Radionuclide found in {n_found} of {len(curation_df)} rows.")

    assign_column(curation_df, "Radionuclide_ID", radionuclides, mode)
    return curation_df


def resolve_path(p: Path, default_dir: Path) -> Path:
    """Bare filename -> default_dir; anything with a directory part is used as given."""
    p = Path(p)
    if p.parent == Path("."):
        return default_dir / p
    return p


def main():
    parser = argparse.ArgumentParser(
        description="Extract radionuclides from the Synonyms column."
    )
    parser.add_argument(
        "input", type=Path,
        help="Input CSV. A filename is looked up in data/intermediate.",
    )
    parser.add_argument(
        "output", type=Path, nargs="?", default=None,
        help="Output CSV. A filename is written next to the input. "
             "Default: <input name>_mapped_radionuclides.csv in the same folder as the input. "
             "Can be skipped if the mode is given directly after the input.",
    )
    parser.add_argument(
        "mode", nargs="?", choices=MODES, default=None,
        help="overwrite: replace existing values in the target column. "
             "fill-missing: only fill empty cells and keep existing values (default).",
    )
    args = parser.parse_args()

    # "input.csv overwrite": argparse puts the mode into the output slot, so detect that here
    output = args.output
    mode = args.mode
    if output is not None and str(output) in MODES:
        if mode is not None:
            parser.error("mode was given twice")
        mode, output = str(output), None
    mode = mode or "fill-missing"

    input_path = resolve_path(args.input, DATA_INTERMEDIATE_PATH)
    if output is None:
        output_path = input_path.with_name(f"{input_path.stem}_mapped_radionuclides.csv")
    else:
        output_path = resolve_path(output, input_path.parent)

    if not input_path.is_file():
        parser.error(f"Input file not found: {input_path}")

    # keep_default_na=False: values like "NA", "N/A" or "null" in other columns stay unchanged
    curation_df = pd.read_csv(input_path, dtype="string", keep_default_na=False)
    if "Synonyms" not in curation_df.columns:
        parser.error(f'Column "Synonyms" not found in {input_path}')

    curation_df = map_radionuclides(curation_df, mode)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    curation_df.to_csv(output_path, index=False)
    print(f"Saved: {output_path}")


if __name__ == "__main__":
    main()