"""This script sorts the rows of a csv file based on the columns "Tracer_ID" and "Tracer_Name".
For every row, "Tracer_ID" is checked first. If it is empty, "Tracer_Name" is checked instead.
If the checked entry does NOT start with "[radionuclide_ID]"
the row is moved to the bottom of the table. All other rows stay where they are.
The relative order within both groups is preserved (stable sort), no values are changed.

Use it like this:
python sort_rows_by_tracer_entry.py -i input.csv -o output.csv

eg. python sort_rows_by_tracer_entry.py -i imageable_genome_normalized.csv -o imageable_genome_sorted.csv"""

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

# [radionuclide_ID]
VALID_START = re.compile(r"^\[(" + "|".join(RADIONUCLIDES.keys()) + r")\]")

TRACER_ID_COL = "Tracer_ID"
TRACER_NAME_COL = "Tracer_Name"


def get_check_value(tracer_id, tracer_name) -> str:
    """Use Tracer_ID if it is not empty, otherwise fall back to Tracer_Name."""
    if pd.notna(tracer_id) and tracer_id.strip():
        return tracer_id.strip()
    if pd.notna(tracer_name) and tracer_name.strip():
        return tracer_name.strip()
    return ""


def sort_rows(df: pd.DataFrame) -> pd.DataFrame:
    """Move all rows whose checked entry does not start with a number pattern to the bottom."""
    check_values = [
        get_check_value(tid, tname)
        for tid, tname in zip(df[TRACER_ID_COL], df[TRACER_NAME_COL])
    ]
    # False = keeps its position (top), True = moved to the bottom
    move_down = pd.Series(
        [not VALID_START.match(v) for v in check_values], index=df.index
    )

    # Stable sort: within each group the original order is kept
    order = move_down.sort_values(kind="stable").index
    sorted_df = df.loc[order].reset_index(drop=True)

    print(f"Moved {move_down.sum()} of {len(df)} rows to the bottom.")
    return sorted_df


def resolve_path(p: Path, default_dir: Path) -> Path:
    """Resolve bare filenames against default_dir; keep paths with directories as given."""
    p = Path(p)
    if p.parent == Path("."):
        return Path(default_dir) / p
    return p


def main():
    parser = argparse.ArgumentParser(
        description="Sort rows of a csv: entries of Tracer_ID (or Tracer_Name if empty) "
                    "not starting with a number pattern are moved to the bottom."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        required=True,
        help="Input CSV file. A bare filename is looked up in data/intermediate "
             "(default: %(default)s)",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Output CSV file. A bare filename is written to data/intermediate "
             "(default: %(default)s)",
    )
    args = parser.parse_args()

    input_path = resolve_path(args.input, DATA_INTERMEDIATE_PATH)
    output_path = resolve_path(args.output, DATA_INTERMEDIATE_PATH)

    if not input_path.is_file():
        parser.error(f"Input file not found: {input_path}")

    df = pd.read_csv(input_path, dtype="string")
    for col in (TRACER_ID_COL, TRACER_NAME_COL):
        if col not in df.columns:
            parser.error(f'Column "{col}" not found in {input_path}')
    print("Moving rows whose Tracer_ID (or Tracer_Name if empty) does not start with a radionuclide pattern to the bottom...")
    sorted_df = sort_rows(df)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    sorted_df.to_csv(output_path, index=False)
    print(f"Saved: {output_path}")

if __name__ == "__main__":
    main()