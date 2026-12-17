"""
Expand the radiopharmaceutical table by disease indication and evidence level.

Uses the existing Radiopharm ID and getDrugInfo API response.
"""

import argparse
import logging
import re
import sys
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import httpx
import pandas as pd

try:
    from .config import (
        STEP_09_RADIOPHARM_DETAILS,
        STEP_08_RADIOPHARM_IDS,
        STEP_10_DISEASES,
        RADIOPHARM_INFO_API,
        RADIOPHARM_DISEASE_FILL_LOG_TXT,
    )
except ImportError:
    from config import (
        STEP_09_RADIOPHARM_DETAILS,
        STEP_08_RADIOPHARM_IDS,
        STEP_10_DISEASES,
        RADIOPHARM_INFO_API,
        RADIOPHARM_DISEASE_FILL_LOG_TXT,
    )

LOGGER = logging.getLogger(__name__)
RADIOPHARM_DRUG_PAGE_URL = "https://radiopharm.idrblab.cn/data/drug?id={drug_id}"


HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (Windows/10.0) AppleWebKit/537.36 "
        "Chrome/160.0 Safari/537.36"
    ),
    "Accept": "application/json, text/plain, */*",
}


def parse_args() -> argparse.Namespace:
    default_input = (
        STEP_09_RADIOPHARM_DETAILS
        if STEP_09_RADIOPHARM_DETAILS.exists()
        else STEP_08_RADIOPHARM_IDS
    )
    parser = argparse.ArgumentParser(
        description="Expand RadioPharm tracers by disease indication."
    )
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        default=Path(default_input),
        help=f"Path to input CSV file (default: {default_input})",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path(STEP_10_DISEASES),
        help=f"Path to output CSV file (default: {STEP_10_DISEASES})",
    )
    parser.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Suppress progress and success messages (errors remain visible).",
    )
    return parser.parse_args()


def configure_logging() -> None:
    log_path = Path(RADIOPHARM_DISEASE_FILL_LOG_TXT)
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


def map_evidence_level(phase: object) -> int | None:
    if pd.isna(phase):
        return None

    text = str(phase).lower().strip()
    if "preclinical" in text or "pre-clinical" in text:
        return 1
    if "approved" in text or "approval" in text:
        return 4
    if re.search(r"\bphase\s*(?:[i]+\b|[1-2]\b)", text):
        return 2
    if re.search(r"\b(?:phase\s*)?(?:3|4|iii|iv)\b", text):
        return 3
    if "fda" in text or "ema" in text:
        return 4
    return None


def get_reference_ids(indication: dict) -> list[str]:
    reference_ids = indication.get("indication_ref", [])
    if isinstance(reference_ids, str):
        reference_ids = [reference_ids]
    if not isinstance(reference_ids, list):
        return []
    return [
        str(reference_id).strip()
        for reference_id in reference_ids
        if reference_id is not None and str(reference_id).strip()
    ]


def extract_year(indication: dict, refs: dict) -> int | None:
    reference_ids = get_reference_ids(indication)
    candidates = list(reference_ids)
    for reference_id in reference_ids:
        reference = refs.get(str(reference_id), {})
        if isinstance(reference, dict):
            candidates.extend(str(reference.get(field, "")) for field in (
                "year",
                "title",
                "journal",
                "pmid",
                "url",
            ))

    candidates.append(str(indication.get("indication_ref", "")))

    years = []
    for candidate in candidates:
        for match in re.findall(r"\b(19\d{2}|20\d{2})\b", str(candidate)):
            year = int(match)
            if 1900 <= year <= 2100:
                years.append(year)
    return min(years) if years else None


def is_generic_fda_search_url(url: str) -> bool:
    parsed = urlsplit(url)
    if (
        parsed.hostname != "www.accessdata.fda.gov"
        or parsed.path != "/scripts/cder/daf/index.cfm"
    ):
        return False
    return any(
        value.casefold() == "basicsearch.process"
        for value in parse_qs(parsed.query).get("event", [])
    )


def extract_reference_urls(indication: dict, refs: dict) -> list[str]:
    urls = []
    for reference_id in get_reference_ids(indication):
        has_valid_url = False
        parsed_reference_id = urlsplit(reference_id)
        if (
            parsed_reference_id.scheme in {"http", "https"}
            and parsed_reference_id.netloc
            and not is_generic_fda_search_url(reference_id)
        ):
            has_valid_url = True
            if reference_id not in urls:
                urls.append(reference_id)

        reference = refs.get(reference_id, {})
        if isinstance(reference, dict):
            reference_urls = reference.get("url", [])
        elif isinstance(reference, str):
            reference_urls = reference
        else:
            reference_urls = []

        if isinstance(reference_urls, str):
            reference_urls = [reference_urls]
        if not isinstance(reference_urls, list):
            continue

        for value in reference_urls:
            url = str(value).strip()
            parsed = urlsplit(url)
            if (
                parsed.scheme in {"http", "https"}
                and parsed.netloc
                and not is_generic_fda_search_url(url)
            ):
                has_valid_url = True
                if url not in urls:
                    urls.append(url)

        if not has_valid_url and isinstance(reference, dict):
            pmid = str(reference.get("pmid", "")).strip()
            if pmid.isdecimal():
                urls.append(f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/")
    return urls


def merge_source_urls(*values: object, excluded_url: str | None = None) -> str | None:
    urls = []
    seen = set()
    for value in values:
        if pd.isna(value):
            continue
        for item in re.split(r"[;\r\n]+", str(value)):
            url = item.strip()
            if (
                url
                and url != excluded_url
                and not is_generic_fda_search_url(url)
                and url not in seen
            ):
                seen.add(url)
                urls.append(url)
    return "\n".join(urls) if urls else None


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
    missing_columns = {"Tracer_ID", "Radiopharm_ID"} - set(df.columns)
    if missing_columns:
        report(
            f"Input CSV is missing required columns: {sorted(missing_columns)}",
            args.quiet,
            logging.ERROR,
        )
        return 1
    if "Source (URL)" not in df.columns:
        df["Source (URL)"] = pd.NA

    for column in ("Disease name", "Evidence Level", "Year"):
        if column not in df.columns:
            df[column] = pd.NA

    df["Disease name"] = df["Disease name"].astype("object")
    df["Evidence Level"] = df["Evidence Level"].astype("object")
    df["Year"] = df["Year"].astype("object")

    expanded_rows = []
    summary = {
        "rows_processed": 0,
        "rows_without_radiopharm_id": 0,
        "api_responses": 0,
        "indications_found": 0,
        "reference_urls_found": 0,
    }
    report(f"Loaded {len(df)} rows from {args.input}", args.quiet)

    with httpx.Client(
        headers=HEADERS,
        timeout=20.0,
        follow_redirects=True,
    ) as client:
        for _, row in df.iterrows():
            summary["rows_processed"] += 1
            radiopharm_id = row.get("Radiopharm_ID")
            if pd.isna(radiopharm_id) or not str(radiopharm_id).strip():
                summary["rows_without_radiopharm_id"] += 1
                expanded_rows.append(row.to_dict())
                continue

            radiopharm_id = str(radiopharm_id).strip()
            info_url = f"{RADIOPHARM_INFO_API}/{radiopharm_id}"
            drug_page_url = RADIOPHARM_DRUG_PAGE_URL.format(drug_id=radiopharm_id)
            info = get_json(client, info_url, args.quiet)
            if info is not None:
                summary["api_responses"] += 1

            indications = []
            refs = {}

            if info:
                general_info = info.get("general_info", {})
                if isinstance(general_info, dict):
                    api_indications = general_info.get("indication", [])
                    if isinstance(api_indications, list):
                        indications = api_indications
                    api_refs = general_info.get("refs", {})
                    if isinstance(api_refs, dict):
                        refs = api_refs

            if not indications:
                new_row = row.to_dict()
                new_row["Source (URL)"] = merge_source_urls(
                    drug_page_url,
                    row.get("Source (URL)"),
                    excluded_url=info_url,
                )
                expanded_rows.append(new_row)
                continue

            seen = {}
            for indication in indications:
                if not isinstance(indication, dict):
                    continue

                disease_name = indication.get("clinical_indication")
                if disease_name is None:
                    continue
                disease_name = str(disease_name).strip()
                if not disease_name:
                    continue

                reference_urls = extract_reference_urls(indication, refs)
                summary["reference_urls_found"] += len(reference_urls)
                evidence_level = map_evidence_level(indication.get("phase"))
                disease_key = disease_name.casefold()
                key = (disease_key, evidence_level)
                if key in seen:
                    row_index = seen[key]
                    expanded_rows[row_index]["Source (URL)"] = merge_source_urls(
                        expanded_rows[row_index].get("Source (URL)"),
                        *reference_urls,
                        excluded_url=info_url,
                    )
                    continue

                new_row = row.to_dict()
                new_row["Disease name"] = disease_name
                new_row["Evidence Level"] = evidence_level
                new_row["Source (URL)"] = merge_source_urls(
                    drug_page_url,
                    row.get("Source (URL)"),
                    *reference_urls,
                    excluded_url=info_url,
                )
                summary["indications_found"] += 1

                api_year = extract_year(indication, refs)
                existing_year = row.get("Year")
                if pd.isna(existing_year) and api_year is not None:
                    new_row["Year"] = api_year

                seen[key] = len(expanded_rows)
                expanded_rows.append(new_row)
            report(f"Processed {row.get('Tracer_ID')} ({radiopharm_id})", args.quiet)

    result = pd.DataFrame(expanded_rows, columns=df.columns)

    if "Evidence Level" in result.columns:
        result["Evidence Level"] = pd.to_numeric(
            result["Evidence Level"], errors="coerce"
        ).astype("Int64")
    if "Year" in result.columns:
        result["Year"] = pd.to_numeric(
            result["Year"], errors="coerce"
        ).astype("Int64")
    for column in ("CID", "SID"):
        if column in result.columns:
            result[column] = result[column].astype("Int64")

    duplicate_keys = ["Tracer_ID", "Disease name", "Evidence Level"]
    result["Source (URL)"] = result.groupby(
        duplicate_keys,
        dropna=False,
    )["Source (URL)"].transform(lambda sources: merge_source_urls(*sources))
    result = result.drop_duplicates(subset=duplicate_keys, keep="first")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output, index=False)
    LOGGER.info("RadioPharm disease-fill summary")
    LOGGER.info("Output rows: %s", len(result))
    for name, count in summary.items():
        LOGGER.info("%s: %s", name, count)
    LOGGER.info("Saved output to %s", args.output)
    LOGGER.info("TXT log: %s", RADIOPHARM_DISEASE_FILL_LOG_TXT)
    report(f"Disease-expanded table saved to {args.output}", args.quiet)
    report(f"Rows: {len(result)}", args.quiet)
    report(f"TXT log saved to {RADIOPHARM_DISEASE_FILL_LOG_TXT}", args.quiet)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
