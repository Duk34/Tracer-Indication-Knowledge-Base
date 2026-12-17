import argparse
import logging
import re
import sys
import time
from pathlib import Path

import pandas as pd
import pubchempy

try:
    from .config import *
except ImportError:
    from config import *


LOG_FILE = PUBCHEM_CID_LOG_CSV
LOGGER = logging.getLogger(__name__)
PUBCHEM_COMPOUND_URL = "https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Fetch PubChem CIDs for compounds in an integrated CSV file."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path(STEP_03_NAMES_CORRECTED),
        help=f"Path to input CSV file (default: {STEP_03_NAMES_CORRECTED})",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path(STEP_04_PUBCHEM_CID),
        help=f"Path to output CSV file (default: {STEP_04_PUBCHEM_CID})",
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
        help="Reject last-resort CID matches without prompting.",
    )
    return parser.parse_args()


def configure_logging() -> None:
    log_path = Path(PUBCHEM_CID_LOG_TXT)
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
    if "Tracer_ID" not in df_main.columns:
        report("Input CSV is missing the required Tracer_ID column.", args.quiet, logging.ERROR)
        return 1

    report(f"Loaded {len(df_main)} rows from {args.input}", args.quiet)
    df_main, last_resort_matches = map_cids_to_dataframe(
        df_main,
        interactive=interactive,
        quiet=args.quiet,
    )
    df_main["CID"] = df_main["CID"].astype(
        "Int64"
    )  # Convert PubChem ID to Int64 to allow for NaN values.
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df_main.to_csv(args.output, index=False)
    log_summary(
        df_main=df_main,
        last_resort_matches=last_resort_matches,
        log_path=PUBCHEM_CID_LOG_TXT,
    )
    report(f"Saved CID results to {args.output}", args.quiet)
    report(f"CSV log saved to {LOG_FILE}", args.quiet)
    report(f"TXT summary saved to {PUBCHEM_CID_LOG_TXT}", args.quiet)
    return 0


# PubChem API uses () instead of [] for nuclides, so the brackets are replaced
# with braces.
def remove_brackets_from_compound_names(compound_name: str) -> str:
    """
    Removes brackets from the compound name.
    Args:
        compound_name: A compound name.
    Returns:
        A compound name with brackets [] replaced with braces ().
    """
    compound_name = compound_name.replace("[", "(", 1).replace("]", ")", 1)
    return compound_name


# Generating permutations of compound names for PubChem API search.
def generate_permutations(compound_name: str) -> list[str]:
    """
    Generates permutations of the compound name to improve the chances of finding
    a match in the PubChem database.
    """
    permutations = []
    compound_name = remove_brackets_from_compound_names(compound_name)
    permutations.append(compound_name)

    # Extract the nuclide and the rest of the compound name using regex.
    match = re.match(r"^\((\d+m?[A-Za-z]+)\)-?(.*)$", compound_name)
    if match:
        nuclide = match.group(1)
        core = match.group(2).lstrip(" -_") if "Zr" not in nuclide else match.group(2).lstrip(" -_").split("-")[-1]

        isotope_match = re.match(r"^(\d+m?)([A-Za-z]+)$", nuclide)
        mass_number = isotope_match.group(1)
        element_symbol = isotope_match.group(2)
        inverted_nuclide = f"{element_symbol}{mass_number}"
        inverted_nuclide_with_space = f"{element_symbol} {mass_number}"
        inverted_nuclide_with_dash = f"{element_symbol}-{mass_number}"
        core_with_removed_nuclide = re.sub(rf"^{element_symbol}(?=-|[A-Z])", "", core).lstrip(" -_")
    else:
        return permutations
    
    permutations.append(f"[{nuclide}]{core}")
    permutations.append(f"({nuclide})-{core}")
    permutations.append(f"{nuclide}-{core}")
    permutations.append(f"{nuclide} {core}")
    permutations.append(f"{core} {nuclide}")
    permutations.append(f"{core} ({nuclide})")
    permutations.append(f"{core} [{inverted_nuclide}]")
    permutations.append(f"{core} {inverted_nuclide}")
    permutations.append(f"{core} ({inverted_nuclide})")
    permutations.append(f"{core} {inverted_nuclide_with_space}")
    permutations.append(f"{core} {inverted_nuclide_with_dash}")

    permutations.append(f"{nuclide} {core_with_removed_nuclide}")
    permutations.append(f"{nuclide}-{core_with_removed_nuclide}")
    permutations.append(f"{core_with_removed_nuclide} {nuclide}")
    permutations.append(f"{core_with_removed_nuclide} ({nuclide})")
    permutations.append(f"{core_with_removed_nuclide} {inverted_nuclide}")
    permutations.append(f"{core_with_removed_nuclide} ({inverted_nuclide})")
    permutations.append(f"{core_with_removed_nuclide} {inverted_nuclide_with_space}")
    permutations.append(f"{core_with_removed_nuclide} {inverted_nuclide_with_dash}")

    # Some additional permutations for specific cases.
    if "·H2O" in core:
        core = core.replace("·H2O", "").strip()
        permutations.append(f"({mass_number}){core}")
    if "DOTA-TATE" in core:
        core_with_removed_nuclide = core_with_removed_nuclide.replace(
            "DOTA-TATE", "DOTATATE"
        ).strip()
        permutations.append(f"{nuclide}-{core_with_removed_nuclide}")

    if "Tc" in nuclide:
        permutations.append(f"Technetium ({nuclide}) {core_with_removed_nuclide}")
        permutations.append(f"Technetium {inverted_nuclide_with_dash} {core_with_removed_nuclide}")
        permutations.append(f"{inverted_nuclide_with_dash.replace('Tc', 'Technetium')} {core}")
        permutations.append(f"Technetium-{nuclide}-{core_with_removed_nuclide}")
        permutations.append(f"Technetium {inverted_nuclide_with_space} {core}")


    permutations.append(core)
    return permutations


# Function to ask PubChem API for the CID of a given compound name.
def ask_api_for_cid(compound_name: str, quiet: bool = False) -> tuple[int | None, str]:
    """
    Asks the PubChem API for the CID of a given compound name.
    """
    try:
        time.sleep(0.25)  # To avoid hitting the API rate limit.
        compound = pubchempy.get_compounds(compound_name, "name")
        if compound:
            return compound[0].cid, compound_name
        return None, compound_name
    except Exception as e:
        report(f"Error while fetching CID for {compound_name}: {e}", quiet, logging.ERROR)
        report("Retrying after 1 second...", quiet, logging.WARNING)
        time.sleep(1)
        try:
            compound = pubchempy.get_compounds(compound_name, "name")
            if compound:
                report(f"Successfully fetched CID for {compound_name} on retry.", quiet)
                return compound[0].cid, compound_name
            report(f"No CID found for {compound_name} on retry.", quiet, logging.WARNING)
            return None, compound_name
        except Exception as e:
            report(
                f"Error while fetching CID for {compound_name} on retry: {e}",
                quiet,
                logging.ERROR,
            )
        return None, compound_name


# Extraction of CID.
def get_cid_from_pubchem(
    compound_names: list[str], quiet: bool = False
) -> tuple[int | None, str, bool]:
    """
    Gets the CID from PubChem for a list of generated compound-name permutations.
    """
    number_of_permutations = len(compound_names)
    if number_of_permutations == 1:
        cid, final_name = ask_api_for_cid(compound_names[0], quiet)
        if cid:
            return cid, final_name, False
        return None, final_name, False

    for i, compound_name in enumerate(compound_names):
        cid, final_name = ask_api_for_cid(compound_name, quiet)
        if cid:
            # The stripped ligand core is appended last by generate_permutations.
            last_resort = i == number_of_permutations - 1
            return cid, final_name, last_resort

    return None, "CID not found", False


# Mapping of CIDs to the main DataFrame.
def map_cids_to_dataframe(
    df: pd.DataFrame,
    interactive: bool = True,
    quiet: bool = False,
) -> tuple[pd.DataFrame, list[dict]]:
    """
    Map CIDs and queue matches found only after stripping the nuclide for review.
    """
    with open(LOG_FILE, "w", encoding="utf-8") as f:
        f.write(
            "Tracer_ID,Compound_Name_used_to_find_CID,CID,"
            "Nuclide_cleaved_off,Permutations\n"
        )

    unique_tracers = df["Tracer_ID"].dropna().unique()
    cids: dict[str, int | None] = {}
    last_resort_matches: list[dict] = []
    review_queue: list[dict] = []
    report(f"Querying PubChem for {len(unique_tracers)} unique tracers...", quiet)

    for index, tracer in enumerate(unique_tracers, start=1):
        compound_names = generate_permutations(tracer)
        cid, final_name, last_resort = get_cid_from_pubchem(compound_names, quiet)
        cids[tracer] = None if last_resort else cid
        candidate = None
        if cid is not None and last_resort:
            candidate = {
                "tracer": tracer,
                "cid": cid,
                "compound_name": final_name,
                "accepted": None,
                "link": PUBCHEM_COMPOUND_URL.format(cid=cid),
            }
            last_resort_matches.append(candidate)
            if interactive:
                review_queue.append(candidate)
            else:
                candidate["accepted"] = False

        with open(LOG_FILE, "a", encoding="utf-8") as f:
            f.write(
                f"{tracer},{final_name},{cid},{last_resort},"
                f"{';'.join(compound_names)}\n"
            )

        if last_resort and cid is not None:
            status = "QUEUED FOR REVIEW" if interactive else "REJECTED (non-interactive)"
            report(
                f"  [{index}/{len(unique_tracers)}] {status}: "
                f"{tracer} -> CID {cid} ({final_name})",
                quiet,
            )
            LOGGER.info(
                "Last-resort CID candidate: tracer=%s cid=%s compound_name=%s link=%s status=%s",
                tracer,
                cid,
                final_name,
                candidate["link"],
                status,
            )
        elif cid is not None:
            report(f"  [{index}/{len(unique_tracers)}] MATCH: {tracer} -> CID {cid}", quiet)
        else:
            report(f"  [{index}/{len(unique_tracers)}] NO CID FOUND: {tracer}", quiet)

    for position, candidate in enumerate(review_queue, start=1):
        print(
            f"\nLast-resort CID candidate {position}/{len(review_queue)}: "
            f"{candidate['tracer']}"
        )
        print(f"  PubChem compound : {candidate['compound_name']} (CID {candidate['cid']})")
        print(f"  Link             : {candidate['link']}")
        candidate["accepted"] = prompt_user_confirmation()
        if candidate["accepted"]:
            cids[candidate["tracer"]] = candidate["cid"]
            status = "ACCEPTED"
        else:
            status = "REJECTED"
        LOGGER.info(
            "Last-resort CID %s: tracer=%s cid=%s link=%s",
            status.lower(),
            candidate["tracer"],
            candidate["cid"],
            candidate["link"],
        )
        report(
            f"  -> {status}: {'CID ' + str(candidate['cid']) if candidate['accepted'] else 'CID left empty'}",
            quiet,
        )

    df["CID"] = df["Tracer_ID"].map(cids)
    return df, last_resort_matches


def prompt_user_confirmation(prompt: str = "Add this CID to the results? [Y/n]: ") -> bool:
    while True:
        answer = input(prompt).strip().lower()
        if answer in {"", "y", "yes"}:
            return True
        if answer in {"n", "no"}:
            return False
        print("Please enter 'Y' (or press Enter) to add the CID, or 'n' to reject it.")


def log_summary(
    df_main: pd.DataFrame,
    last_resort_matches: list[dict],
    log_path: Path = PUBCHEM_CID_LOG_TXT,
) -> None:
    """
    Write the run summary and last-resort review decisions to the TXT log.
    """
    df_log = pd.read_csv(LOG_FILE)
    total_rows = len(df_main)
    total_tracers = len(df_log)
    candidate_cids = int(df_log["CID"].notna().sum())
    matched_rows = int(df_main["CID"].notna().sum())
    tracers_with_cid = int(df_main.loc[df_main["CID"].notna(), "Tracer_ID"].nunique())
    last_resort_accepted = sum(bool(match["accepted"]) for match in last_resort_matches)
    last_resort_rejected = len(last_resort_matches) - last_resort_accepted
    last_resort_tracers = {match["tracer"] for match in last_resort_matches}
    last_resort_rows = int(df_main["Tracer_ID"].isin(last_resort_tracers).sum())

    LOGGER.info("PubChem CID mapping summary")
    LOGGER.info("Input rows: %s", total_rows)
    LOGGER.info("Unique tracers processed: %s", total_tracers)
    LOGGER.info("Unique tracers with a CID candidate: %s", candidate_cids)
    LOGGER.info("Unique tracers with a CID saved in output: %s", tracers_with_cid)
    LOGGER.info("Rows with a CID saved in output: %s/%s", matched_rows, total_rows)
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
            "Last-resort summary: tracer=%s cid=%s compound_name=%s status=%s link=%s",
            match["tracer"],
            match["cid"],
            match["compound_name"],
            status,
            match["link"],
        )
    LOGGER.info("CSV log: %s", LOG_FILE)
    LOGGER.info("TXT summary: %s", log_path)

if __name__ == "__main__":
    sys.exit(main())