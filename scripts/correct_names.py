# There happens to be some compounds in the integrated table that are not correctly named, 
# so this script corrects the names of those compounds.

import pandas as pd
import argparse
from pathlib import Path

try:
    from .config import (
        STEP_02_MERGED,
        STEP_03_NAMES_CORRECTED,
        CORRECTED_NAMES,
    )
except ImportError:
    from config import (
        INTEGRATED_TABLE,
        INTEGRATED_TABLE_CORRECTED,
        CORRECTED_NAMES,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Correct tracer names in an integrated CSV file."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path(STEP_02_MERGED),
        help=f"Path to input CSV file (default: {STEP_02_MERGED})",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path(STEP_03_NAMES_CORRECTED),
        help=f"Path to output CSV file (default: {STEP_03_NAMES_CORRECTED})",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    df = pd.read_csv(args.input)
    df["Tracer_ID"] = df["Tracer_ID"].replace(CORRECTED_NAMES)
    df["Tracer_ID"] = df["Tracer_ID"].str.strip()
    df[["CID", "SID"]] = df[["CID", "SID"]].astype("Int64")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)
    print(f"Saved corrected table to {args.output}")


if __name__ == "__main__":
    main()