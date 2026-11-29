import argparse
import logging
import sys
import time
from pathlib import Path

import pandas as pd
import pubchempy

try:
    from .config import (
        STEP_05_PUBCHEM_SID,
        STEP_06_SYNONYMS,
        PUBCHEM_SYNONYMS_LOG_TXT,
    )
except ImportError:
    from config import (
        INTEGRATED_TABLE_SID,
        INTEGRATED_TABLE_SYNONYMS,
        PUBCHEM_SYNONYMS_LOG_TXT,
    )


LOGGER = logging.getLogger(__name__)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Fetch and merge PubChem compound and substance synonyms."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path(STEP_05_PUBCHEM_SID),
        help=f"Path to input CSV file (default: {STEP_05_PUBCHEM_SID})",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path(STEP_06_SYNONYMS),
        help=f"Path to output CSV file (default: {STEP_06_SYNONYMS})",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Suppress progress and success messages (errors remain visible).",
    )
    return parser.parse_args()


def configure_logging() -> None:
    log_path = Path(PUBCHEM_SYNONYMS_LOG_TXT)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        filename=log_path,
        filemode="w",
        encoding="utf-8",
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        force=True,
    )


def report(message: str, quiet: bool = False, level: int = logging.INFO) -> None:
    LOGGER.log(level, message)
    if not quiet or level >= logging.ERROR:
        stream = sys.stderr if level >= logging.WARNING else sys.stdout
        print(message, file=stream)


def main() -> int:
    args = parse_args()
    configure_logging()
    LOGGER.info(
        "Run started: input=%s output=%s quiet=%s",
        args.input,
        args.output,
        args.quiet,
    )

    if not args.input.is_file():
        report(f"Input file not found: {args.input}", args.quiet, logging.ERROR)
        return 1

    df = pd.read_csv(args.input)
    missing_columns = {"CID", "SID"} - set(df.columns)
    if missing_columns:
        report(
            f"Input CSV is missing required columns: {sorted(missing_columns)}",
            args.quiet,
            logging.ERROR,
        )
        return 1
    if "Synonyms" not in df.columns:
        df["Synonyms"] = pd.NA

    report(f"Loaded {len(df)} rows from {args.input}", args.quiet)
    df, summary = fetch_synonyms(df, quiet=args.quiet)
    df["CID"] = df["CID"].astype("Int64")
    df["SID"] = df["SID"].astype("Int64")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)

    LOGGER.info("PubChem synonym fetching summary")
    LOGGER.info("Rows processed: %s", len(df))
    for identifier_type in ("CID", "SID"):
        counts = summary[identifier_type]
        LOGGER.info(
            "%s lookups: attempted=%s succeeded=%s failed=%s synonyms_added=%s",
            identifier_type,
            counts["attempted"],
            counts["succeeded"],
            counts["failed"],
            counts["synonyms_added"],
        )
    LOGGER.info("Saved output to %s", args.output)
    LOGGER.info("TXT summary: %s", PUBCHEM_SYNONYMS_LOG_TXT)
    report(f"Saved synonyms to {args.output}", args.quiet)
    report(f"TXT summary saved to {PUBCHEM_SYNONYMS_LOG_TXT}", args.quiet)
    return 0


def fetch_synonyms(
    df: pd.DataFrame, quiet: bool = False
) -> tuple[pd.DataFrame, dict[str, dict[str, int]]]:
    """Fetch PubChem synonyms and merge them with existing values."""
    df_with_cid = df[df["CID"].notna()].copy()
    df_with_sid = df[df["SID"].notna()].copy()

    cid_to_existing_syns = (
        df_with_cid.groupby(df_with_cid["CID"].astype(int))["Synonyms"]
        .apply(parse_synonyms)
        .to_dict()
    )
    sid_to_existing_syns = (
        df_with_sid.groupby(df_with_sid["SID"].astype(int))["Synonyms"]
        .apply(parse_synonyms)
        .to_dict()
    )
    summary = {
        "CID": {"attempted": 0, "succeeded": 0, "failed": 0, "synonyms_added": 0},
        "SID": {"attempted": 0, "succeeded": 0, "failed": 0, "synonyms_added": 0},
    }

    for cid in df_with_cid["CID"].dropna().unique():
        cid_int = int(cid)
        summary["CID"]["attempted"] += 1
        synonyms = fetch_pubchem_synonyms("CID", cid_int, quiet)
        if synonyms is None:
            summary["CID"]["failed"] += 1
        else:
            summary["CID"]["succeeded"] += 1
            existing_synonyms = cid_to_existing_syns.setdefault(cid_int, set())
            new_synonyms = synonyms - existing_synonyms
            summary["CID"]["synonyms_added"] += len(new_synonyms)
            existing_synonyms.update(synonyms)
            report(f"Fetched {len(synonyms)} synonyms for CID {cid_int}.", quiet)

    for sid in df_with_sid["SID"].dropna().unique():
        sid_int = int(sid)
        summary["SID"]["attempted"] += 1
        synonyms = fetch_pubchem_synonyms("SID", sid_int, quiet)
        if synonyms is None:
            summary["SID"]["failed"] += 1
        else:
            summary["SID"]["succeeded"] += 1
            existing_synonyms = sid_to_existing_syns.setdefault(sid_int, set())
            new_synonyms = synonyms - existing_synonyms
            summary["SID"]["synonyms_added"] += len(new_synonyms)
            existing_synonyms.update(synonyms)
            report(f"Fetched {len(synonyms)} synonyms for SID {sid_int}.", quiet)

    cid_str_map = {
        cid: ";".join(sorted(syns))
        for cid, syns in cid_to_existing_syns.items()
        if syns
    }
    sid_str_map = {
        sid: ";".join(sorted(syns))
        for sid, syns in sid_to_existing_syns.items()
        if syns
    }

    mask_cid = df["CID"].notna()
    df.loc[mask_cid, "Synonyms"] = (
        df.loc[mask_cid, "CID"]
        .astype(int)
        .map(cid_str_map)
        .fillna(df.loc[mask_cid, "Synonyms"])
    )
    mask_sid = df["SID"].notna()
    sid_synonyms = (
        df.loc[mask_sid, "SID"]
        .astype(int)
        .map(sid_str_map)
    )
    df.loc[mask_sid, "Synonyms"] = [
        merge_synonyms(existing, fetched)
        for existing, fetched in zip(df.loc[mask_sid, "Synonyms"], sid_synonyms)
    ]
    return df, summary


def fetch_pubchem_synonyms(
    identifier_type: str, identifier: int, quiet: bool = False
) -> set[str] | None:
    """Fetch synonyms for one CID or SID, retrying once after a failure."""
    for attempt in range(2):
        if attempt:
            report(
                f"Retrying synonym lookup for {identifier_type} {identifier} after 1 second.",
                quiet,
                logging.WARNING,
            )
            time.sleep(1)
        else:
            time.sleep(0.25)

        try:
            if identifier_type == "CID":
                record = pubchempy.Compound.from_cid(identifier)
            elif identifier_type == "SID":
                record = pubchempy.Substance.from_sid(identifier)
            else:
                raise ValueError(f"Unsupported PubChem identifier type: {identifier_type}")
            synonyms = record.synonyms
            return {str(value).strip() for value in synonyms if str(value).strip()}
        except Exception as exc:
            report(
                f"Error fetching synonyms for {identifier_type} {identifier}: {exc}",
                quiet,
                logging.ERROR,
            )
    return None


def parse_synonyms(series: pd.Series) -> set[str]:
    result = set()
    for value in series.dropna():
        result.update(
            synonym.strip()
            for synonym in str(value).split(";")
            if synonym.strip()
        )
    return result


def merge_synonyms(existing: object, fetched: object) -> object:
    synonyms = set()
    for value in (existing, fetched):
        if pd.isna(value):
            continue
        synonyms.update(
            synonym.strip()
            for synonym in str(value).split(";")
            if synonym.strip()
        )
    return ";".join(sorted(synonyms)) if synonyms else pd.NA


if __name__ == "__main__":
    sys.exit(main())