"""Command line interface: `tikb <command> INPUT OUTPUT`.

Each command reads a CSV, runs one step and writes a CSV.
Snakemake calls these commands; you can also run one by hand to test a step.
Messages go to the terminal (stderr). Snakemake saves them in logs/ (rule `log:`).
"""

import argparse
import logging

import pandas as pd

from tikb import kg
from tikb.duplicates import merge_duplicates
from tikb.enrich import targets
from tikb.enrich.pubchem import cid, names, sid, synonyms
from tikb.enrich.radiopharm import data, diseases, ids
from tikb.manual import apply_manual, clear_indications, merge_names
from tikb.sources import imageable_genome, radiopharmabank

COMMANDS = {
    "radiopharmabank": "RadiopharmaBank CSV exports (INPUT is their folder) -> our scheme (needs --manual)",
    "imageable-genome": "Imageable Genome Excel file -> our scheme",
    "pubchem-cid": "add PubChem CIDs (needs --matches, optional --manual)",
    "pubchem-sid": "add PubChem SIDs for tracers without CID (needs --matches)",
    "pubchem-synonyms": "add PubChem synonyms for each CID/SID",
    "target-ids": "translate target names into UniProt and Gene IDs (MyGene.info)",
    "target-genes": "add Gene IDs and species for UniProt IDs (MyGene.info)",
    "target-proteins": "add UniProt IDs and species for human Gene IDs (MyGene.info)",
    "merge-duplicates": "one row per tracer, target and disease",
    "radiopharm-ids": "add RadioPharm IDs (needs --candidates, optional --manual)",
    "radiopharm-data": "fill type, synonyms and targets from RadioPharm",
    "radiopharm-diseases": "one row per tracer and disease from RadioPharm",
    "tracer-names": "one name for tracers that are listed under two (needs --manual)",
    "wrong-indications": "remove tracer-disease pairs that are wrong (needs --manual)",
    "kg-export": "write tracers, targets and indications CSVs for Neo4j into the OUTPUT folder",
}

# Int64 keeps whole numbers even when some are missing (otherwise pandas makes 5793 -> 5793.0).
INT_COLUMNS = {"CID": "Int64", "SID": "Int64", "Evidence Level": "Int64", "Year": "Int64"}

# Commands that accept --manual, and the column the decisions overwrite.
MANUAL_COLUMNS = {"pubchem-cid": "CID", "radiopharm-ids": "Radiopharm_ID"}

# Commands that cannot run without --manual, and what the file holds.
NEEDS_MANUAL = {
    "radiopharmabank": "corrected target IDs",
    "tracer-names": "old and new names",
    "wrong-indications": "tracer-disease pairs to remove",
}

# Parent of all tikb loggers: the modules use logging.getLogger(__name__),
# e.g. "tikb.enrich.targets", so their messages end up here too.
log = logging.getLogger("tikb")


def setup_logging() -> None:
    """Print tikb messages with time and level to the terminal (stderr)."""
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    log.addHandler(handler)
    log.setLevel(logging.INFO)


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="tikb", description="Tracer-Indication-Knowledge-Base"
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name, help_text in COMMANDS.items():
        sub = subparsers.add_parser(name, help=help_text)
        sub.add_argument("input", help="input CSV (radiopharmabank: folder, imageable-genome: xlsx)")
        sub.add_argument("output", help="output CSV (kg-export: output folder)")
        sub.add_argument(
            "--matches", help="CSV that shows which name spelling PubChem found"
        )
        sub.add_argument(
            "--manual", help="CSV with manual decisions; they win over the step's result"
        )
        sub.add_argument(
            "--candidates", help="CSV with RadioPharm hits to check by hand"
        )
    args = parser.parse_args()
    if args.command in NEEDS_MANUAL:
        if not args.manual:
            parser.error(f"{args.command} needs --manual ({NEEDS_MANUAL[args.command]})")
    elif args.manual and args.command not in MANUAL_COLUMNS:
        parser.error(f"{args.command} does not take --manual")
    setup_logging()
    log.info("tikb %s: %s -> %s", args.command, args.input, args.output)

    if args.command == "radiopharmabank":  # reads several CSVs from a folder, not one CSV
        df = radiopharmabank.build_table(args.input, args.manual)
    elif args.command == "imageable-genome":  # reads an Excel file
        df = imageable_genome.build_table(args.input)
    else:
        # Gene IDs are text, because a cell can hold several ("915;916")
        df = pd.read_csv(args.input, dtype={**INT_COLUMNS, "Target gene_ID": str})

    if args.command == "kg-export":  # writes three CSVs into a folder, not one CSV
        kg.export(df, args.output)
        return

    if args.command in ("pubchem-cid", "pubchem-sid"):
        if not args.matches:
            parser.error(f"{args.command} needs --matches")
        if args.command == "pubchem-cid":
            df, matches = cid.add_cids(df)
            id_column = "CID"
        else:
            df, matches = sid.add_sids(df)
            id_column = "SID"
        matches.to_csv(args.matches, index=False)
        log.info(names.summary(matches, id_column))
    elif args.command == "pubchem-synonyms":
        df = synonyms.add_synonyms(df)
    elif args.command == "target-ids":
        df = targets.add_target_ids(df)
    elif args.command == "target-genes":
        df = targets.add_genes(df)
    elif args.command == "target-proteins":
        df = targets.add_proteins(df)
    elif args.command == "merge-duplicates":
        df = merge_duplicates(df)
    elif args.command == "radiopharm-ids":
        if not args.candidates:
            parser.error("radiopharm-ids needs --candidates")
        df, candidates = ids.add_radiopharm_ids(df)
        if args.manual:  # tracers decided by hand need no second look
            decided = pd.read_csv(args.manual)["Tracer_ID"]
            candidates = candidates[~candidates["Tracer_ID"].isin(decided)]
        candidates.to_csv(args.candidates, index=False)
        log.info(
            "Tracers without RadioPharm ID, to check by hand: %d (see %s)",
            candidates["Tracer_ID"].nunique(), args.candidates,
        )
    elif args.command == "radiopharm-data":
        df = data.add_radiopharm_data(df)
    elif args.command == "radiopharm-diseases":
        df = diseases.expand_diseases(df)
    elif args.command == "tracer-names":
        df = merge_names(df, args.manual)
    elif args.command == "wrong-indications":
        df = clear_indications(df, args.manual)

    if args.command in MANUAL_COLUMNS and args.manual:
        df = apply_manual(df, MANUAL_COLUMNS[args.command], args.manual)

    # Again before saving, because a step may rebuild the table and lose the types.
    df = df.astype(
        {column: t for column, t in INT_COLUMNS.items() if column in df.columns}
    )
    df.to_csv(args.output, index=False)
    log.info("Saved %d rows to %s", len(df), args.output)


if __name__ == "__main__":
    main()
