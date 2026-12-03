"""
Translate target protein names into UniProt and NCBI Gene IDs.

Run this script before radiopharm_data_fill.py.
"""

import argparse
import logging
import re
import sys
from pathlib import Path
from urllib.parse import quote

import mygene
import pandas as pd

try:
    from .config import (
        STEP_06_SYNONYMS,
        STEP_07_PROTEINS,
        TARGET_ID_MAPPING,
        TARGET_ID_FILL_LOG_TXT,
    )
except ImportError:
    from config import (
        STEP_06_SYNONYMS,
        STEP_07_PROTEINS,
        TARGET_ID_MAPPING,
        TARGET_ID_FILL_LOG_TXT,
    )

LOGGER = logging.getLogger(__name__)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Map target protein names to UniProt and NCBI Gene IDs."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path(STEP_06_SYNONYMS),
        help=f"Path to input CSV file (default: {STEP_06_SYNONYMS})",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path(STEP_07_PROTEINS),
        help=f"Path to output CSV file (default: {STEP_07_PROTEINS})",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Suppress progress and success messages (errors remain visible).",
    )
    return parser.parse_args()


def configure_logging() -> None:
    log_path = Path(TARGET_ID_FILL_LOG_TXT)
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


def split_target_name(value: object) -> list[str]:
    if pd.isna(value):
        return []

    text = str(value).strip()
    if not text:
        return []

    parts = []
    for semicolon_part in text.split(";"):
        parts.extend(part.strip() for part in semicolon_part.split("/") if part.strip())
    return list(dict.fromkeys(parts))


def swiss_prot_id(uniprot: object) -> str | None:
    if isinstance(uniprot, dict):
        swiss_prot = uniprot.get("Swiss-Prot")
        if isinstance(swiss_prot, list):
            return str(swiss_prot[0]) if swiss_prot else None
        if swiss_prot:
            return str(swiss_prot)
    return None


def merge_ids(*values: object) -> str | None:
    ids = []
    for value in values:
        if pd.isna(value):
            continue
        for item in str(value).split(";"):
            item = item.strip()
            if re.fullmatch(r"\d+\.0", item):
                item = item[:-2]
            if item and item not in ids:
                ids.append(item)
    return ";".join(ids) if ids else None


def merge_source_urls(*values: object) -> str | None:
    urls = []
    seen = set()
    for value in values:
        if pd.isna(value):
            continue
        for item in re.split(r"[;\r\n]+", str(value)):
            url = item.strip()
            if url and url not in seen:
                seen.add(url)
                urls.append(url)
    return "\n".join(urls) if urls else None


def target_source_urls(protein_ids: object, gene_ids: object) -> list[str]:
    urls = []
    protein_text = "" if pd.isna(protein_ids) else str(protein_ids)
    gene_text = merge_ids(gene_ids) or ""
    for protein_id in protein_text.split(";"):
        protein_id = protein_id.strip()
        if protein_id:
            urls.append(
                f"https://www.uniprot.org/uniprotkb/{quote(protein_id, safe='')}/entry"
            )
    for gene_id in gene_text.split(";"):
        gene_id = gene_id.strip()
        if gene_id.isdecimal():
            urls.append(f"https://www.ncbi.nlm.nih.gov/gene/{gene_id}")
    return list(dict.fromkeys(urls))


def query_mygene(
    name: str,
    client: mygene.MyGeneInfo,
    quiet: bool = False,
) -> tuple[str | None, str | None]:
    try:
        matches = client.querymany(
            [name],
            scopes="symbol,name,alias",
            fields="symbol,entrezgene,uniprot",
            species="human",
        )
    except Exception as exc:
        report(f"MyGene query failed for {name}: {exc}", quiet, logging.ERROR)
        return None, None

    if not isinstance(matches, list):
        report(f"MyGene returned an unexpected response for {name}.", quiet, logging.ERROR)
        return None, None

    for match in matches:
        if not isinstance(match, dict):
            continue
        if "notfound" in match:
            continue

        symbol = str(match.get("symbol", "")).strip()
        if symbol.lower() != name.lower():
            continue

        protein_id = swiss_prot_id(match.get("uniprot"))
        gene_id = match.get("entrezgene")
        return protein_id, str(gene_id) if gene_id is not None else None

    return None, None


def map_target_name(
    name: str,
    client: mygene.MyGeneInfo,
    quiet: bool = False,
) -> tuple[str | None, str | None]:
    fallback = TARGET_ID_MAPPING.get(name)
    if fallback:
        return fallback["protein"], fallback["gene"]

    protein_id, gene_id = query_mygene(name, client, quiet)
    if protein_id or gene_id:
        return protein_id, gene_id

    fallback = TARGET_ID_MAPPING.get(name.lower())
    if fallback:
        return fallback["protein"], fallback["gene"]

    return None, None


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
    required_columns = {"Target protein_ID", "Target gene_ID"}
    missing_columns = required_columns - set(df.columns)
    if missing_columns:
        report(
            f"Input CSV is missing required columns: {sorted(missing_columns)}",
            args.quiet,
            logging.ERROR,
        )
        return 1
    if "Source (URL)" not in df.columns:
        df["Source (URL)"] = pd.NA

    df["Target protein_ID"] = df["Target protein_ID"].astype("object")
    df["Target gene_ID"] = df["Target gene_ID"].astype("object")
    df["Source (URL)"] = df["Source (URL)"].astype("object")

    report(f"Loaded {len(df)} rows from {args.input}", args.quiet)
    client = mygene.MyGeneInfo()
    unresolved = []
    summary = {
        "rows_processed": 0,
        "target_names_processed": 0,
        "rows_with_target_ids": 0,
        "target_source_links": 0,
    }

    for index, value in df["Target protein_ID"].items():
        summary["rows_processed"] += 1
        if pd.isna(value):
            gene_ids = merge_ids(df.at[index, "Target gene_ID"])
            df.at[index, "Target gene_ID"] = gene_ids
            source_links = target_source_urls(
                value,
                gene_ids,
            )
            if source_links:
                df.at[index, "Source (URL)"] = merge_source_urls(
                    df.at[index, "Source (URL)"],
                    *source_links,
                )
                summary["rows_with_target_ids"] += 1
                summary["target_source_links"] += len(source_links)
            continue

        text = str(value).strip()
        if not text:
            gene_ids = merge_ids(df.at[index, "Target gene_ID"])
            df.at[index, "Target gene_ID"] = gene_ids
            source_links = target_source_urls(
                value,
                gene_ids,
            )
            if source_links:
                df.at[index, "Source (URL)"] = merge_source_urls(
                    df.at[index, "Source (URL)"],
                    *source_links,
                )
                summary["rows_with_target_ids"] += 1
                summary["target_source_links"] += len(source_links)
            continue

        target_names = split_target_name(text)
        summary["target_names_processed"] += len(target_names)
        fallback = TARGET_ID_MAPPING.get(text)
        if fallback:
            protein_ids = fallback["protein"]
            gene_ids = fallback["gene"]
        else:
            protein_ids = []
            gene_ids = []

            for name in target_names:
                if re.fullmatch(r"[OPQ][0-9][A-Z0-9]{3}[0-9]", name):
                    protein_ids.append(name)
                    continue
                protein_id, gene_id = map_target_name(name, client, args.quiet)
                if protein_id:
                    protein_ids.append(protein_id)
                if gene_id:
                    gene_ids.append(gene_id)
                if not protein_id and not gene_id:
                    unresolved.append(name)

            protein_ids = merge_ids(*protein_ids)
            gene_ids = merge_ids(*gene_ids)

        df.at[index, "Target protein_ID"] = protein_ids
        merged_gene_ids = merge_ids(
            df.at[index, "Target gene_ID"],
            gene_ids,
        )
        df.at[index, "Target gene_ID"] = merged_gene_ids
        source_links = target_source_urls(protein_ids, merged_gene_ids)
        if source_links:
            df.at[index, "Source (URL)"] = merge_source_urls(
                df.at[index, "Source (URL)"],
                *source_links,
            )
            summary["target_source_links"] += len(source_links)
        if protein_ids or merged_gene_ids:
            summary["rows_with_target_ids"] += 1
        report(f"Processed target IDs for row {index}", args.quiet)

    unresolved = list(dict.fromkeys(unresolved))
    summary["unresolved_target_names"] = len(unresolved)
    for name in unresolved:
        LOGGER.warning("Unresolved target name: %s", name)
    if unresolved:
        report("Unresolved target names:", args.quiet, logging.WARNING)
        for name in unresolved:
            report(f"  - {name}", args.quiet, logging.WARNING)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)
    LOGGER.info("Target ID mapping summary")
    for name, count in summary.items():
        LOGGER.info("%s: %s", name, count)
    LOGGER.info("Saved output to %s", args.output)
    LOGGER.info("TXT log: %s", TARGET_ID_FILL_LOG_TXT)
    report(f"Mapped target table saved to {args.output}", args.quiet)
    report(f"TXT log saved to {TARGET_ID_FILL_LOG_TXT}", args.quiet)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
