import argparse
import logging
import sys
import time
from pathlib import Path

import pandas as pd
import pubchempy

try:
    from .config import *
    from .pubchem_cid_fetch import generate_permutations
except ImportError:
    from config import *
    from pubchem_cid_fetch import generate_permutations


LOG_FILE = PUBCHEM_SID_LOG_CSV
LOGGER = logging.getLogger(__name__)
PUBCHEM_SUBSTANCE_URL = "https://pubchem.ncbi.nlm.nih.gov/substance/{sid}"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Fetch PubChem SIDs for compounds without a CID."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path(STEP_04_PUBCHEM_CID),
        help=f"Path to input CSV file (default: {STEP_04_PUBCHEM_CID})",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path(STEP_05_PUBCHEM_SID),
        help=f"Path to output CSV file (default: {STEP_05_PUBCHEM_SID})",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Suppress progress and success messages (errors and prompts remain visible).",
    )
    parser.add_argument(
        "--non-interactive",
        action="store_true",
        help="Reject last-resort SID matches without prompting.",
    )
    return parser.parse_args()


def configure_logging() -> None:
    log_path = Path(PUBCHEM_SID_LOG_TXT)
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
    interactive = not args.non_interactive and sys.stdin.isatty()
    LOGGER.info(
        "Run started: input=%s output=%s interactive=%s quiet=%s",
        args.input,
        args.output,
        interactive,
        args.quiet,
    )
    if args.non_interactive:
        LOGGER.info("Non-interactive mode enabled; last-resort matches will be rejected.")
    elif not interactive:
        report(
            "Non-interactive terminal detected; last-resort matches will be rejected.",
            args.quiet,
            logging.WARNING,
        )

    if not args.input.is_file():
        report(f"Input file not found: {args.input}", args.quiet, logging.ERROR)
        return 1

    df_main = pd.read_csv(args.input)
    missing_columns = {"CID", "Tracer_ID"} - set(df_main.columns)
    if missing_columns:
        report(
            f"Input CSV is missing required columns: {sorted(missing_columns)}",
            args.quiet,
            logging.ERROR,
        )
        return 1

    report(f"Loaded {len(df_main)} rows from {args.input}", args.quiet)
    df_main, last_resort_matches = map_sids_to_dataframe(
        df_main,
        interactive=interactive,
        quiet=args.quiet,
    )
    df_main["SID"] = df_main["SID"].astype("Int64")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df_main.to_csv(args.output, index=False)
    log_summary(
        df_main=df_main,
        last_resort_matches=last_resort_matches,
        log_path=PUBCHEM_SID_LOG_TXT,
    )
    report(f"Saved SID results to {args.output}", args.quiet)
    report(f"CSV log saved to {LOG_FILE}", args.quiet)
    report(f"TXT summary saved to {PUBCHEM_SID_LOG_TXT}", args.quiet)
    return 0


def ask_api_for_sid(
    compound_name: str, quiet: bool = False
) -> tuple[int | None, str]:
    """Ask the PubChem API for the SID of a compound name."""
    try:
        time.sleep(0.25)
        substance = pubchempy.get_substances(compound_name, "name")
        if substance:
            return substance[0].sid, compound_name
        return None, compound_name
    except Exception as exc:
        report(f"Error while fetching SID for {compound_name}: {exc}", quiet, logging.ERROR)
        report("Retrying after 1 second...", quiet, logging.WARNING)
        time.sleep(1)
        try:
            substance = pubchempy.get_substances(compound_name, "name")
            if substance:
                report(f"Successfully fetched SID for {compound_name} on retry.", quiet)
                return substance[0].sid, compound_name
            report(f"No SID found for {compound_name} on retry.", quiet, logging.WARNING)
            return None, compound_name
        except Exception as exc:
            report(
                f"Error while fetching SID for {compound_name} on retry: {exc}",
                quiet,
                logging.ERROR,
            )
        return None, compound_name


def get_sid_from_pubchem(
    compound_names: list[str], quiet: bool = False
) -> tuple[int | None, str, bool]:
    """Get an SID from PubChem using generated compound-name permutations."""
    number_of_permutations = len(compound_names)
    if number_of_permutations == 1:
        sid, final_name = ask_api_for_sid(compound_names[0], quiet)
        if sid:
            return sid, final_name, False
        return None, final_name, False

    for index, compound_name in enumerate(compound_names):
        sid, final_name = ask_api_for_sid(compound_name, quiet)
        if sid:
            # The stripped ligand core is appended last by generate_permutations.
            last_resort = index == number_of_permutations - 1
            return sid, final_name, last_resort

    return None, "SID not found", False


def map_sids_to_dataframe(
    df: pd.DataFrame,
    interactive: bool = True,
    quiet: bool = False,
) -> tuple[pd.DataFrame, list[dict]]:
    """Map SIDs for rows without a CID and queue last-resort matches for review."""
    if "CID" not in df.columns:
        raise ValueError("The input DataFrame must contain a CID column.")

    with open(LOG_FILE, "w", encoding="utf-8") as file:
        file.write(
            "Tracer_ID,Compound_Name_used_to_find_SID,SID,"
            "Nuclide_cleaved_off,Permutations\n"
        )

    missing_cid = df["CID"].isna()
    tracers_without_cid = df.loc[missing_cid, "Tracer_ID"].dropna().unique()
    sids: dict[str, int | None] = {}
    last_resort_matches: list[dict] = []
    review_queue: list[dict] = []
    report(f"Querying PubChem for {len(tracers_without_cid)} unique tracers without a CID...", quiet)

    for index, tracer in enumerate(tracers_without_cid, start=1):
        compound_names = generate_permutations(tracer)
        sid, final_name, last_resort = get_sid_from_pubchem(compound_names, quiet)
        sids[tracer] = None if last_resort else sid
        candidate = None
        if sid is not None and last_resort:
            candidate = {
                "tracer": tracer,
                "sid": sid,
                "compound_name": final_name,
                "accepted": None,
                "link": PUBCHEM_SUBSTANCE_URL.format(sid=sid),
            }
            last_resort_matches.append(candidate)
            if interactive:
                review_queue.append(candidate)
            else:
                candidate["accepted"] = False

        with open(LOG_FILE, "a", encoding="utf-8") as file:
            file.write(
                f"{tracer},{final_name},{sid},{last_resort},"
                f"{';'.join(compound_names)}\n"
            )

        if last_resort and sid is not None:
            status = "QUEUED FOR REVIEW" if interactive else "REJECTED (non-interactive)"
            report(
                f"  [{index}/{len(tracers_without_cid)}] {status}: "
                f"{tracer} -> SID {sid} ({final_name})",
                quiet,
            )
            LOGGER.info(
                "Last-resort SID candidate: tracer=%s sid=%s compound_name=%s link=%s status=%s",
                tracer,
                sid,
                final_name,
                candidate["link"],
                status,
            )
        elif sid is not None:
            report(f"  [{index}/{len(tracers_without_cid)}] MATCH: {tracer} -> SID {sid}", quiet)
        else:
            report(f"  [{index}/{len(tracers_without_cid)}] NO SID FOUND: {tracer}", quiet)

    for position, candidate in enumerate(review_queue, start=1):
        print(
            f"\nLast-resort SID candidate {position}/{len(review_queue)}: "
            f"{candidate['tracer']}"
        )
        print(f"  PubChem substance : {candidate['compound_name']} (SID {candidate['sid']})")
        print(f"  Link              : {candidate['link']}")
        candidate["accepted"] = prompt_user_confirmation()
        if candidate["accepted"]:
            sids[candidate["tracer"]] = candidate["sid"]
            status = "ACCEPTED"
        else:
            status = "REJECTED"
        LOGGER.info(
            "Last-resort SID %s: tracer=%s sid=%s link=%s",
            status.lower(),
            candidate["tracer"],
            candidate["sid"],
            candidate["link"],
        )
        report(
            f"  -> {status}: {'SID ' + str(candidate['sid']) if candidate['accepted'] else 'SID left empty'}",
            quiet,
        )

    if "SID" not in df.columns:
        df["SID"] = pd.NA
    df.loc[missing_cid, "SID"] = df.loc[missing_cid, "Tracer_ID"].map(sids)
    return df, last_resort_matches


def prompt_user_confirmation(prompt: str = "Add this SID to the results? [Y/n]: ") -> bool:
    while True:
        answer = input(prompt).strip().lower()
        if answer in {"", "y", "yes"}:
            return True
        if answer in {"n", "no"}:
            return False
        print("Please enter 'Y' (or press Enter) to add the SID, or 'n' to reject it.")


def log_summary(
    df_main: pd.DataFrame,
    last_resort_matches: list[dict],
    log_path: Path = PUBCHEM_SID_LOG_TXT,
) -> None:
    """Write the run summary and last-resort review decisions to the TXT log."""
    df_log = pd.read_csv(LOG_FILE)
    missing_cid = df_main["CID"].isna()
    total_rows = int(missing_cid.sum())
    total_tracers = len(df_log)
    candidate_sids = int(df_log["SID"].notna().sum())
    matched_rows = int(df_main.loc[missing_cid, "SID"].notna().sum())
    tracers_with_sid = int(df_main.loc[missing_cid & df_main["SID"].notna(), "Tracer_ID"].nunique())
    last_resort_accepted = sum(bool(match["accepted"]) for match in last_resort_matches)
    last_resort_rejected = len(last_resort_matches) - last_resort_accepted
    last_resort_tracers = {match["tracer"] for match in last_resort_matches}
    last_resort_rows = int(
        (missing_cid & df_main["Tracer_ID"].isin(last_resort_tracers)).sum()
    )

    LOGGER.info("PubChem SID mapping summary")
    LOGGER.info("Rows eligible for SID lookup (CID missing): %s", total_rows)
    LOGGER.info("Unique tracers processed: %s", total_tracers)
    LOGGER.info("Unique tracers with an SID candidate: %s", candidate_sids)
    LOGGER.info("Unique tracers with an SID saved in output: %s", tracers_with_sid)
    LOGGER.info("Eligible rows with an SID saved in output: %s/%s", matched_rows, total_rows)
    LOGGER.info(
        "Last-resort matches requiring nuclide removal: %s unique tracers "
        "(%s input rows); accepted=%s rejected=%s",
        len(last_resort_matches),
        last_resort_rows,
        last_resort_accepted,
        last_resort_rejected,
    )
    for match in last_resort_matches:
        status = "accepted" if match["accepted"] else "rejected"
        LOGGER.info(
            "Last-resort summary: tracer=%s sid=%s compound_name=%s status=%s link=%s",
            match["tracer"],
            match["sid"],
            match["compound_name"],
            status,
            match["link"],
        )
    LOGGER.info("CSV log: %s", LOG_FILE)
    LOGGER.info("TXT summary: %s", log_path)


if __name__ == "__main__":
    sys.exit(main())
