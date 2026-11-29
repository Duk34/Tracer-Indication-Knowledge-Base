"""
Populate the radiopharmaceutical table using the RadioPharm REST API.
"""

import argparse
import logging
import re
import sys
from pathlib import Path

import httpx
import pandas as pd

try:
    from .config import (
        STEP_08_RADIOPHARM_IDS,
        STEP_09_RADIOPHARM_DETAILS,
        RADIOPHARM_INFO_API,
        RADIOPHARM_DRUG_DESCRIPTION,
        RADIOPHARM_TARGET_INFO,
        RADIOPHARM_DATA_FILL_LOG_TXT,
    )
except ImportError:
    from config import (
        INTEGRATED_TABLE_RADIOPHARM,
        INTEGRATED_TABLE_RADIOPHARM_POPULATED,
        RADIOPHARM_INFO_API,
        RADIOPHARM_DRUG_DESCRIPTION,
        RADIOPHARM_TARGET_INFO,
        RADIOPHARM_DATA_FILL_LOG_TXT,
    )


LOGGER = logging.getLogger(__name__)
RADIOPHARM_DRUG_PAGE_URL = "https://radiopharm.idrblab.cn/data/drug?id={drug_id}"


HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (Windows NT 10.0; Win64; x64; rv:160.0) "
        "Gecko/20100101 Firefox/160.0"
    ),
    "Accept": "application/json, text/plain, */*",
    "Origin": "https://radiopharm.idrblab.cn",
    "Referer": "https://radiopharm.idrblab.cn/search-drug",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Populate the radiopharmaceutical table from the RadioPharm API."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path(STEP_08_RADIOPHARM_IDS),
        help=f"Path to input CSV file (default: {STEP_08_RADIOPHARM_IDS})",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path(STEP_09_RADIOPHARM_DETAILS),
        help=f"Path to output CSV file (default: {STEP_09_RADIOPHARM_DETAILS})",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Suppress progress and success messages (errors remain visible).",
    )
    return parser.parse_args()


def configure_logging() -> None:
    log_path = Path(RADIOPHARM_DATA_FILL_LOG_TXT)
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


def get_json(
    client: httpx.Client, url: str, quiet: bool = False
) -> dict | None:
    try:
        response = client.get(url)
        response.raise_for_status()
        data = response.json()
        if isinstance(data, dict):
            return data
        report(f"Unexpected JSON response from {url}", quiet, logging.ERROR)
        return None
    except httpx.HTTPError as exc:
        report(f"Request failed for {url}: {exc}", quiet, logging.ERROR)
        return None
    except ValueError as exc:
        report(f"Invalid JSON returned by {url}: {exc}", quiet, logging.ERROR)
        return None


def get_target_ids(description: dict) -> list[str]:
    targets = description.get("description_targets", [])
    target_ids = []

    if not isinstance(targets, list):
        return target_ids

    for target in targets:
        if not isinstance(target, dict):
            continue

        target_id = target.get("target_id")
        if not target_id and isinstance(target.get("target_info"), dict):
            target_id = target["target_info"].get("target_id")

        if target_id:
            target_ids.append(str(target_id))

    return list(dict.fromkeys(target_ids))


def normalize_type(drug_type: object) -> str | None:
    if pd.isna(drug_type):
        return None

    normalized = str(drug_type).strip().lower()
    if "antibody" in normalized:
        return "antibody"
    if "peptide" in normalized:
        return "peptide"
    if "compound" in normalized or "element" in normalized:
        return "small molecule"
    if "small molecule" in normalized:
        return "small molecule"
    return None


def merge_ids(existing: object, *new_values: object) -> str | None:
    ids = []
    for value in (existing, *new_values):
        if pd.isna(value):
            continue
        for item in str(value).split(";"):
            item = item.strip()
            if item and item not in ids:
                ids.append(item)
    return ";".join(ids) if ids else None


def merge_synonyms(existing: object, *new_values: object) -> str | None:
    synonyms = []
    seen = set()

    for value in (existing, *new_values):
        if pd.isna(value):
            continue
        for synonym in str(value).split(";"):
            synonym = synonym.strip()
            normalized = " ".join(synonym.split()).casefold()
            if synonym and normalized not in seen:
                seen.add(normalized)
                synonyms.append(synonym)

    return ";".join(synonyms) if synonyms else None


def merge_source_urls(
    *values: object, excluded_url: str | None = None
) -> str | None:
    urls = []
    seen = set()
    for value in values:
        if pd.isna(value):
            continue
        for item in re.split(r"[;\r\n]+", str(value)):
            url = item.strip()
            if url and url != excluded_url and url not in seen:
                seen.add(url)
                urls.append(url)
    return "\n".join(urls) if urls else None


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
    required_columns = {
        "Tracer_ID",
        "Radiopharm_ID",
        "Type",
        "Synonyms",
        "Target protein_ID",
        "Target gene_ID",
        "Source (URL)",
    }
    missing_columns = required_columns - set(df.columns)
    if missing_columns:
        report(
            f"Input CSV is missing required columns: {sorted(missing_columns)}",
            args.quiet,
            logging.ERROR,
        )
        return 1

    report(f"Loaded {len(df)} rows from {args.input}", args.quiet)
    df["Type"] = df["Type"].astype("object")
    df["Synonyms"] = df["Synonyms"].astype("object")
    df["Target protein_ID"] = df["Target protein_ID"].astype("object")
    df["Target gene_ID"] = df["Target gene_ID"].astype("object")
    df["Source (URL)"] = df["Source (URL)"].astype("object")

    summary = {
        "rows_with_id": 0,
        "rows_without_id": 0,
        "info_success": 0,
        "description_success": 0,
        "target_requests": 0,
        "target_success": 0,
    }
    with httpx.Client(
        headers=HEADERS,
        timeout=20.0,
        follow_redirects=True,
    ) as client:
        for index, row in df.iterrows():
            radiopharm_id = row.get("Radiopharm_ID")
            if pd.isna(radiopharm_id):
                summary["rows_without_id"] += 1
                continue

            radiopharm_id = str(radiopharm_id).strip()
            if not radiopharm_id:
                summary["rows_without_id"] += 1
                continue
            summary["rows_with_id"] += 1

            info_url = f"{RADIOPHARM_INFO_API}/{radiopharm_id}"
            description_url = f"{RADIOPHARM_DRUG_DESCRIPTION}/{radiopharm_id}"

            info = get_json(client, info_url, args.quiet)
            description = get_json(client, description_url, args.quiet)
            if info is not None:
                summary["info_success"] += 1
            if description is not None:
                summary["description_success"] += 1

            if info:
                general_info = info.get("general_info", {})
                if isinstance(general_info, dict):
                    drug_type = general_info.get("drug_type")
                    if drug_type:
                        df.at[index, "Type"] = normalize_type(drug_type)

                    api_synonyms = general_info.get("synonyms")
                    if api_synonyms:
                        df.at[index, "Synonyms"] = merge_synonyms(
                            row.get("Synonyms"),
                            api_synonyms,
                        )

            drug_page_url = RADIOPHARM_DRUG_PAGE_URL.format(drug_id=radiopharm_id)
            df.at[index, "Source (URL)"] = merge_source_urls(
                drug_page_url,
                row.get("Source (URL)"),
                excluded_url=info_url,
            )

            if not description:
                report(f"Processed {row['Tracer_ID']} ({radiopharm_id}); no description data.", args.quiet)
                continue

            uniprot_ids = []
            gene_ids = []
            for target_id in get_target_ids(description):
                target_url = f"{RADIOPHARM_TARGET_INFO}/{target_id}"
                summary["target_requests"] += 1
                target = get_json(client, target_url, args.quiet)
                if not target:
                    continue
                summary["target_success"] += 1

                target_info = target.get("general_info", {})
                if not isinstance(target_info, dict):
                    continue

                uniprot_id = target_info.get("uniprot_id")
                gene_id = target_info.get("gene_id")
                if uniprot_id:
                    uniprot_ids.append(str(uniprot_id))
                if gene_id:
                    gene_ids.append(str(gene_id))

            df.at[index, "Target protein_ID"] = (
                merge_ids(row.get("Target protein_ID"), *uniprot_ids)
            )
            df.at[index, "Target gene_ID"] = (
                merge_ids(row.get("Target gene_ID"), *gene_ids)
            )

            report(f"Populated {row['Tracer_ID']} ({radiopharm_id})", args.quiet)

    df["Type"] = df["Type"].map(normalize_type)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)
    LOGGER.info("RadioPharm data-fill summary")
    LOGGER.info("Rows processed: %s", len(df))
    for name, count in summary.items():
        LOGGER.info("%s: %s", name, count)
    LOGGER.info("Saved output to %s", args.output)
    LOGGER.info("TXT log: %s", RADIOPHARM_DATA_FILL_LOG_TXT)
    report(f"Populated radiopharmaceutical table saved to {args.output}", args.quiet)
    report(f"TXT log saved to {RADIOPHARM_DATA_FILL_LOG_TXT}", args.quiet)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
