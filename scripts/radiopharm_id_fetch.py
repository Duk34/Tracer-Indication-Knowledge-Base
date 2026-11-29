"""
Fetch and verify RadioPharm internal IDs (Radiopharm_ID) via the RadioPharm REST API.

Matching cascade (strictly restricted to entries matching the expected radionuclide):
1. PubChem CID match (verified against the RadioPharm drug detail endpoint).
2. Exact case-insensitive match on Tracer_ID.
3. Exact case-insensitive match on any entry from Synonyms.
4. Normalized fuzzy matching (stripping nuclide notations in any order, brackets,
   whitespace, and punctuation) with interactive user confirmation (Y/n).
"""

try:
    from .config import (
        STEP_07_PROTEINS,
        RADIOPHARM_API_URL,
        RADIOPHARM_INFO_API,
        STEP_08_RADIOPHARM_IDS,
        RADIOPHARM_ID_LOG_TXT
    )
except ImportError:
    from config import (
        INTEGRATED_TABLE_PROTEIN_ID,
        RADIOPHARM_API_URL,
        RADIOPHARM_INFO_API,
        INTEGRATED_TABLE_RADIOPHARM,
        RADIOPHARM_ID_LOG_TXT
    )

import argparse
import logging
import math
from pathlib import Path
import sys
import time
import httpx
import pandas as pd
import re
from difflib import SequenceMatcher


RADIOPHARM_DRUG_PAGE_URL = "https://radiopharm.idrblab.cn/data/drug?id={drug_id}"
MAX_API_RETRIES = 3
RETRY_BACKOFF_SECONDS = 0.5
LOGGER = logging.getLogger(__name__)

# Radiometals whose chemical symbol is frequently repeated right after the bracketed
# isotope (e.g., '[68Ga]Ga-FAPI-04', '[99mTc]Tc-MIP-1404', '[111In]In-RM2').
# Non-metals (F, C, N, O, I) are excluded so prefixes like '[18F]FDG' or '[18F]FAPI'
# are never truncated.
RADIOMETAL_SYMBOLS = {
    "ga", "tc", "cu", "in", "zr", "lu", "sc", "rb", "tl",
    "ac", "pb", "mn", "bi", "re", "sm", "ho", "y",
}

GREEK_TO_LATIN = str.maketrans({
    "α": "a", "β": "b", "γ": "g", "δ": "d",
    "Α": "a", "Β": "b", "Γ": "g", "Δ": "d",
})


def similarity_score(value: str) -> float:
  """Parse a finite similarity score in the inclusive range 0-1."""
  try:
    score = float(value)
  except ValueError as exc:
    raise argparse.ArgumentTypeError("must be a number between 0 and 1") from exc
  if not math.isfinite(score) or not 0.0 <= score <= 1.0:
    raise argparse.ArgumentTypeError("must be a number between 0 and 1")
  return score


def positive_timeout(value: str) -> float:
  """Parse a finite positive timeout value."""
  try:
    timeout = float(value)
  except ValueError as exc:
    raise argparse.ArgumentTypeError("must be a positive number") from exc
  if not math.isfinite(timeout) or timeout <= 0.0:
    raise argparse.ArgumentTypeError("must be a positive number")
  return timeout


def parse_args() -> argparse.Namespace:
  """Parse optional CLI arguments so the script can run standalone or inside Snakemake."""
  parser = argparse.ArgumentParser(
      description=(
          "Fetch and verify RadioPharm internal IDs (Radiopharm_ID) for tracers "
          "using the RadioPharm REST API."
      )
  )
  parser.add_argument(
      "-i",
      "--input",
      type=Path,
      default=Path(STEP_07_PROTEINS),
      help=f"Path to input CSV file (default: {STEP_07_PROTEINS})",
  )
  parser.add_argument(
      "-o",
      "--output",
      type=Path,
      default=Path(STEP_08_RADIOPHARM_IDS),
      help=f"Path to output CSV file (default: {STEP_08_RADIOPHARM_IDS})",
  )
  parser.add_argument(
      "--non-interactive",
      action="store_true",
      help=(
          "Disable interactive Y/n confirmation for fuzzy matches "
          "(unconfirmed fuzzy matches are left empty; recommended for Snakemake)."
      ),
  )
  parser.add_argument(
      "--timeout",
      type=positive_timeout,
      default=15.0,
      help="HTTP request timeout in seconds (default: 15.0).",
  )
  parser.add_argument(
      "--min-score",
      type=similarity_score,
      default=0.45,
      help="Minimum normalized similarity score (0.0-1.0; default: 0.45).",
  )
  return parser.parse_args()


def configure_logging() -> None:
  log_path = Path(RADIOPHARM_ID_LOG_TXT)
  log_path.parent.mkdir(parents=True, exist_ok=True)
  logging.basicConfig(
      filename=log_path,
      filemode="w",
      encoding="utf-8",
      level=logging.INFO,
      format="%(asctime)s %(levelname)s %(message)s",
      force=True,
  )


def log_and_print(message: str, level: int = logging.INFO) -> None:
  print(message)
  LOGGER.log(level, message)


def main() -> None:
  args = parse_args()
  configure_logging()
  start_time = time.perf_counter()

  print("=" * 70)
  print("[START] fetch_radiopharm_id.py")
  print(f"  Input CSV  : {args.input}")
  print(f"  Output CSV : {args.output}")
  print(f"  Log file   : {RADIOPHARM_ID_LOG_TXT}")
  print("=" * 70)
  LOGGER.info(
      "Run started: input=%s output=%s timeout=%s min_score=%s",
      args.input,
      args.output,
      args.timeout,
      args.min_score,
  )

  if not args.input.exists():
    message = f"[ERROR] Input file not found: {args.input}"
    print(message, file=sys.stderr)
    LOGGER.error(message)
    sys.exit(1)

  df = pd.read_csv(args.input, dtype={"CID": "string"})
  print(f"[INFO] Loaded {len(df)} rows and {len(df.columns)} columns.")
  LOGGER.info("Loaded %s rows and %s columns", len(df), len(df.columns))

  # Verify mandatory columns
  required_cols = {"Tracer_ID", "Radionuclide_ID"}
  missing_required = required_cols - set(df.columns)
  if missing_required:
    message = f"[ERROR] Missing required columns in input CSV: {sorted(missing_required)}"
    print(message, file=sys.stderr)
    LOGGER.error(message)
    sys.exit(1)

  # Ensure optional helper columns exist (useful when running on external CSVs via --input)
  for optional_col in ("CID", "Synonyms"):
    if optional_col not in df.columns:
      message = (
          f"[WARN] Optional column '{optional_col}' not found in input CSV; "
          "proceeding without it."
      )
      log_and_print(message, logging.WARNING)
      df[optional_col] = pd.NA

  # Auto-disable interactive prompts if running headless (e.g., inside Snakemake)
  if args.non_interactive:
    interactive = False
  elif not sys.stdin.isatty():
    message = (
        "[WARN] Non-interactive terminal detected (stdin is not a TTY). "
        "Switching to non-interactive mode automatically."
    )
    log_and_print(message, logging.WARNING)
    interactive = False
  else:
    interactive = True

  headers = {
      "User-Agent": (
          "Mozilla/5.0 (Windows NT 10.0; Win64; x64; rv:160.0) "
          "Gecko/20100101 Firefox/160.0"
      ),
      "Accept": "application/json, text/plain, */*",
      "Origin": "https://radiopharm.idrblab.cn",
      "Referer": "https://radiopharm.idrblab.cn/search-drug",
  }

  with httpx.Client(
      headers=headers, timeout=args.timeout, follow_redirects=True
  ) as client:
    df_out = assign_radiopharm_ids(
        df=df,
        client=client,
        interactive=interactive,
        min_fuzzy_score=args.min_score,
    )

  # Save results
  args.output.parent.mkdir(parents=True, exist_ok=True)
  df_out.to_csv(args.output, index=False)

  # Final run summary
  matched_rows = int(df_out["Radiopharm_ID"].notna().sum())
  unique_tracers = df_out[["Tracer_ID", "Radionuclide_ID"]].drop_duplicates()
  unique_matched = (
      df_out.loc[df_out["Radiopharm_ID"].notna(), ["Tracer_ID", "Radionuclide_ID"]]
      .drop_duplicates()
  )
  elapsed = time.perf_counter() - start_time

  print("\n" + "=" * 70)
  print("[DONE] RadioPharm ID fetching complete")
  print(f"  Unique tracers matched : {len(unique_matched)}/{len(unique_tracers)}")
  print(f"  Total rows matched     : {matched_rows}/{len(df_out)}")
  print(f"  Rows left empty        : {len(df_out) - matched_rows}/{len(df_out)}")
  print(f"  Elapsed time           : {elapsed:.1f}s")
  print(f"  Saved output to        : {args.output}")
  print(f"  Log file               : {RADIOPHARM_ID_LOG_TXT}")
  print("=" * 70)
  LOGGER.info(
      "Run complete: unique_matched=%s/%s matched_rows=%s/%s elapsed_seconds=%.1f output=%s",
      len(unique_matched),
      len(unique_tracers),
      matched_rows,
      len(df_out),
      elapsed,
      args.output,
  )

# =============================================================================
# 1. NORMALIZATION & PARSING HELPERS
# =============================================================================

def normalize_nuclide(nuclide: object) -> str:
    """Standardize radionuclide representation (e.g. '<sup>18</sup>F' or '[18F]' -> '18f')."""
    if pd.isna(nuclide) or not str(nuclide).strip():
        return ""
    clean = re.sub(r"<[^>]+>", "", str(nuclide))
    return re.sub(r"[\[\]\(\)\s\-_]", "", clean).lower()


def clean_cid(cid: object) -> int | None:
    """Convert a CSV or API CID value to an integer, preserving missing values."""
    if pd.isna(cid):
        return None
    if isinstance(cid, bool):
        return None
    if isinstance(cid, int):
        return cid if cid > 0 else None
    if isinstance(cid, float):
        if not math.isfinite(cid) or not cid.is_integer() or cid <= 0:
            return None
        return int(cid)

    s = str(cid).strip()
    if not s or s.lower() in {"nan", "none", "na"}:
        return None
    if re.fullmatch(r"\d+\.0+", s):
        s = s.split(".", 1)[0]
    if not s.isdigit():
        return None
    parsed_cid = int(s)
    return parsed_cid if parsed_cid > 0 else None


def parse_synonyms(synonyms: object) -> list[str]:
    """Parse semicolon-separated synonyms string or list into a clean list of unique strings."""
    if synonyms is None or (not isinstance(synonyms, list) and pd.isna(synonyms)):
        return []
    raw_items = synonyms if isinstance(synonyms, list) else str(synonyms).split(";")
    cleaned = [str(item).strip() for item in raw_items if str(item).strip()]
    return list(dict.fromkeys(cleaned))


def normalize_ligand_name(name: str, radionuclide: str) -> str:
    """
    Strip radionuclide notations in all common orderings (e.g., '18F-PSMA-1007',
    '[18F]-ASEM', 'Piflufolastat F-18', '[(18)F]-PFH', 'F18-Fluorothymidine',
    '[68Ga]Ga-FAPI-04', '[99mTc]Tc-MIP-1404'), normalize Greek letters, and remove
    all whitespace, hyphens, brackets, and punctuation.
    """
    if not name or pd.isna(name):
        return ""

    text = re.sub(r"<[^>]+>", "", str(name)).strip()
    text = text.translate(GREEK_TO_LATIN)

    norm_nuc = normalize_nuclide(radionuclide)
    nuc_match = re.fullmatch(r"(\d+)(m?)([a-z]+)", norm_nuc)

    if nuc_match:
        mass_num, meta_flag, elem = nuc_match.groups()
        # Allow optional metastable 'm' in either position (e.g., 99mTc, Tc-99m, mTc-99)
        meta_opt = "m?" if meta_flag else ""
        esc_elem = re.escape(elem)

        # Matches both '18F' / '(18)F' / '18-F' and 'F-18' / 'F 18' / 'F18'
        mass_then_elem = rf"\(?{mass_num}{meta_opt}\)?\s*[-]?\s*{esc_elem}"
        elem_then_mass = rf"{meta_opt}{esc_elem}\s*[-]?\s*\(?{mass_num}{meta_opt}\)?"
        nuclide_core = rf"(?:{mass_then_elem}|{elem_then_mass})"

        # 1. Remove bracketed nuclide expressions: [18F], (18F), [(18)F], [F18]
        #    If followed by a repeated radiometal prefix (e.g., '[68Ga]Ga-'), remove that too.
        if elem in RADIOMETAL_SYMBOLS:
            bracket_pattern = (
                rf"[\[\(]\s*{nuclide_core}\s*[\]\)]"
                rf"(?:\s*-?\s*{esc_elem}(?=[-_\sA-Z]))?"
            )
        else:
            bracket_pattern = rf"[\[\(]\s*{nuclide_core}\s*[\]\)]"
        text = re.sub(bracket_pattern, " ", text, flags=re.IGNORECASE)

        # 2. Remove unbracketed nuclide expressions: '18F-PSMA-1007', 'Piflufolastat F-18', 'F18-FLT'
        unbracket_mass_first = rf"(?<![A-Za-z0-9]){mass_then_elem}(?![a-z])"
        unbracket_elem_first = rf"(?<![A-Za-z0-9]){elem_then_mass}(?![0-9])"
        text = re.sub(unbracket_mass_first, " ", text, flags=re.IGNORECASE)
        text = re.sub(unbracket_elem_first, " ", text, flags=re.IGNORECASE)

        # 3. Handle leftover leading radiometal prefix (e.g., 'Ga-FAPI-04' -> 'FAPI-04'),
        #    strictly requiring hyphen, space, or uppercase next char (preserves 'Tetrofosmin').
        if elem in RADIOMETAL_SYMBOLS:
            text = re.sub(
                rf"^\s*{esc_elem}(?=[-_\sA-Z])", "", text, flags=re.IGNORECASE
            )

    # Finally lowercase and strip all non-alphanumeric characters
    return re.sub(r"[^a-z0-9]", "", text.lower())


# =============================================================================
# 2. RADIOPHARM API HELPERS
# =============================================================================

def request_with_retries(
    client: httpx.Client,
    method: str,
    url: str,
    delay: float,
    **kwargs: object,
) -> httpx.Response:
    """Retry transient transport failures and HTTP 429/5xx responses."""
    for attempt in range(MAX_API_RETRIES + 1):
        if delay > 0:
            time.sleep(delay)
        try:
            response = client.request(method, url, **kwargs)
        except httpx.TransportError as exc:
            if attempt == MAX_API_RETRIES:
                raise
            wait = RETRY_BACKOFF_SECONDS * (2 ** attempt)
            LOGGER.warning(
                "Transient %s request failure for %s (attempt %s/%s): %s; retrying in %.1fs",
                method,
                url,
                attempt + 1,
                MAX_API_RETRIES + 1,
                exc,
                wait,
            )
            time.sleep(wait)
            continue

        if response.status_code == 429 or response.status_code >= 500:
            if attempt == MAX_API_RETRIES:
                response.raise_for_status()
            wait = RETRY_BACKOFF_SECONDS * (2 ** attempt)
            LOGGER.warning(
                "Transient HTTP %s for %s (attempt %s/%s); retrying in %.1fs",
                response.status_code,
                url,
                attempt + 1,
                MAX_API_RETRIES + 1,
                wait,
            )
            time.sleep(wait)
            continue

        response.raise_for_status()
        return response

    raise RuntimeError("API retry loop exhausted unexpectedly")


def query_radiopharm_search(
    keyword: str | int,
    client: httpx.Client,
    delay: float = 0.15,
) -> list[dict]:
    """Query RadioPharm postSearchDrugResult API and return the list of result dicts."""
    keyword_text = str(keyword).strip() if keyword is not None else ""
    if not keyword_text:
        return []
    payload = {"api": "fullText", "keyword": keyword_text}
    try:
        response = request_with_retries(
            client,
            "POST",
            RADIOPHARM_API_URL,
            delay,
            json=payload,
        )
        data = response.json()
    except (httpx.HTTPError, ValueError) as exc:
        log_and_print(
            f"  [API ERROR] Search failed for keyword='{keyword_text}': {exc}",
            logging.ERROR,
        )
        return []

    if not isinstance(data, dict):
        log_and_print(
            f"  [API ERROR] Search returned an unexpected response for keyword='{keyword_text}'.",
            logging.ERROR,
        )
        return []
    results = data.get("result")
    return [item for item in results if isinstance(item, dict)] if isinstance(results, list) else []


def fetch_drug_cid(
    drug_id: str,
    client: httpx.Client,
    cid_cache: dict[str, int | None],
    delay: float = 0.10,
) -> int | None:
    """
    Fetch PubChem CID for a given RadioPharm drug_id from getDrugInfo/{drug_id}.
    Uses an in-memory cache to avoid redundant HTTP requests.
    """
    if drug_id in cid_cache:
        return cid_cache[drug_id]

    url = f"{RADIOPHARM_INFO_API}/{drug_id}"
    headers = {"Referer": RADIOPHARM_DRUG_PAGE_URL.format(drug_id=drug_id)}
    try:
        response = request_with_retries(
            client,
            "GET",
            url,
            delay,
            headers=headers,
        )
        data = response.json()
    except (httpx.HTTPError, ValueError) as exc:
        log_and_print(
            f"  [API ERROR] getDrugInfo failed for {drug_id}: {exc}",
            logging.ERROR,
        )
        cid_cache[drug_id] = None
        return None

    general_info = data.get("general_info") if isinstance(data, dict) else None
    if not isinstance(general_info, dict):
        log_and_print(
            f"  [API ERROR] getDrugInfo returned an unexpected response for {drug_id}.",
            logging.ERROR,
        )
        found_cid = None
    else:
        found_cid = clean_cid(general_info.get("cid"))

    cid_cache[drug_id] = found_cid
    return found_cid


def collect_nuclide_verified_candidates(
    tracer_id: str,
    radionuclide: str,
    cid: int | None,
    client: httpx.Client,
) -> tuple[list[dict], list[dict]]:
    """
    Query the RadioPharm API and filter all returned entries by radionuclide.

    Returns:
        cid_candidates: Nuclide-verified candidates returned from direct CID search.
        name_candidates: Deduplicated nuclide-verified candidates from tracer name
                         (and stripped ligand core fallback if needed).
    """
    target_nuc = normalize_nuclide(radionuclide)
    if not target_nuc:
        return [], []

    def filter_by_nuclide(items: list[dict]) -> list[dict]:
        return [
            item for item in items
            if normalize_nuclide(item.get("nuclide_name")) == target_nuc
            and item.get("drug_id")
        ]

    # Direct search by CID (returns 0 or very few highly specific results)
    cid_candidates = filter_by_nuclide(query_radiopharm_search(cid, client)) if cid else []

    # Primary search by Tracer_ID
    merged_by_id: dict[str, dict] = {}
    for item in cid_candidates:
        merged_by_id[item["drug_id"]] = item

    for item in filter_by_nuclide(query_radiopharm_search(tracer_id, client)):
        merged_by_id.setdefault(item["drug_id"], item)

    # Fallback search by stripped ligand core if Tracer_ID search returned nothing
    if not merged_by_id:
        stripped_core = normalize_ligand_name(tracer_id, radionuclide)
        if len(stripped_core) >= 3:
            for item in filter_by_nuclide(query_radiopharm_search(stripped_core, client)):
                merged_by_id.setdefault(item["drug_id"], item)

    return cid_candidates, list(merged_by_id.values())


# =============================================================================
# 3. SINGLE-ENTRY MATCHING CASCADE
# =============================================================================

def resolve_radiopharm_match(
    tracer_id: str,
    radionuclide: str,
    client: httpx.Client,
    cid: object = None,
    synonyms: object = None,
    cid_cache: dict[str, int | None] | None = None,
    max_cid_detail_checks: int = 10,
    min_fuzzy_score: float = 0.45,
) -> dict:
    """
    Resolve the RadioPharm ID for a single tracer using the strict matching cascade.

    Returns a dictionary with keys:
        status: 'matched' | 'fuzzy' | 'not_found'
        method: 'cid' | 'exact_tracer_id' | 'exact_synonym' | 'fuzzy' | None
        drug_id: str | None
        drug_name: str | None
        score: float
        matched_query_norm: str | None
        candidate_norm: str | None
    """
    if cid_cache is None:
        cid_cache = {}

    cleaned_cid = clean_cid(cid)
    synonym_list = parse_synonyms(synonyms)

    # Step 1: Query API and filter strictly by radionuclide
    cid_candidates, candidates = collect_nuclide_verified_candidates(
        tracer_id=tracer_id,
        radionuclide=radionuclide,
        cid=cleaned_cid,
        client=client,
    )

    if not candidates:
        return {
            "status": "not_found",
            "method": None,
            "drug_id": None,
            "drug_name": None,
            "score": 0.0,
            "matched_query_norm": None,
            "candidate_norm": None,
        }

    # Step 2: CID match (highest confidence — stop immediately if verified)
    if cleaned_cid:
        # Check direct CID search hits first; fall back to a capped check on name hits
        to_verify = cid_candidates if cid_candidates else candidates[:max_cid_detail_checks]
        for item in to_verify:
            rp_id = item["drug_id"]
            if fetch_drug_cid(rp_id, client, cid_cache) == cleaned_cid:
                return {
                    "status": "matched",
                    "method": "cid",
                    "drug_id": rp_id,
                    "drug_name": item.get("drug_name", ""),
                    "score": 1.0,
                    "matched_query_norm": cleaned_cid,
                    "candidate_norm": cleaned_cid,
                }

    # Step 3: Exact match between Tracer_ID and RadioPharm drug_name
    tracer_lower = str(tracer_id).strip().lower()
    for item in candidates:
        rp_name = str(item.get("drug_name", "")).strip()
        if rp_name.lower() == tracer_lower:
            return {
                "status": "matched",
                "method": "exact_tracer_id",
                "drug_id": item["drug_id"],
                "drug_name": rp_name,
                "score": 1.0,
                "matched_query_norm": tracer_lower,
                "candidate_norm": rp_name.lower(),
            }

    # Step 4: Exact match between any Synonym and RadioPharm drug_name
    synonym_lower_set = {syn.lower() for syn in synonym_list}
    if synonym_lower_set:
        for item in candidates:
            rp_name = str(item.get("drug_name", "")).strip()
            if rp_name.lower() in synonym_lower_set:
                return {
                    "status": "matched",
                    "method": "exact_synonym",
                    "drug_id": item["drug_id"],
                    "drug_name": rp_name,
                    "score": 1.0,
                    "matched_query_norm": rp_name.lower(),
                    "candidate_norm": rp_name.lower(),
                }

    # Step 5: Normalized fuzzy matching (remove nuclide in all forms, spaces, punctuation)
    query_norms = {
        normalize_ligand_name(name, radionuclide)
        for name in ([tracer_id] + synonym_list)
    }
    # Ignore empty or single-character normalized tokens to avoid spurious noise
    query_norms = {q for q in query_norms if len(q) >= 2}

    best_candidate = None
    best_score = 0.0
    best_query_norm = None
    best_cand_norm = None

    for item in candidates:
        rp_name = str(item.get("drug_name", "")).strip()
        cand_norm = normalize_ligand_name(rp_name, radionuclide)
        if len(cand_norm) < 2:
            continue

        for q_norm in query_norms:
            score = SequenceMatcher(None, q_norm, cand_norm).ratio()
            if score > best_score:
                best_score = score
                best_candidate = item
                best_query_norm = q_norm
                best_cand_norm = cand_norm

    if best_candidate and best_score >= min_fuzzy_score:
      if best_score == 1.0 and len(best_query_norm or "") >= 3:
        return {
            "status": "matched",
            "method": "normalized_exact",
            "drug_id": best_candidate["drug_id"],
            "drug_name": str(best_candidate.get("drug_name", "")).strip(),
            "score": best_score,
            "matched_query_norm": best_query_norm,
            "candidate_norm": best_cand_norm,
        }

      return {
          "status": "fuzzy",
          "method": "fuzzy",
          "drug_id": best_candidate["drug_id"],
          "drug_name": str(best_candidate.get("drug_name", "")).strip(),
          "score": best_score,
          "matched_query_norm": best_query_norm,
          "candidate_norm": best_cand_norm,
      }

    return {
        "status": "not_found",
        "method": None,
        "drug_id": None,
        "drug_name": None,
        "score": best_score,
        "matched_query_norm": best_query_norm,
        "candidate_norm": best_cand_norm,
    }


# =============================================================================
# 4. BATCH RUNNER WITH INTERACTIVE (x/y) FUZZY CONFIRMATION
# =============================================================================

def prompt_user_confirmation(prompt: str = "Keep this match? [Y/n]: ") -> bool:
    """Prompt the user in the terminal for a Y/n decision (Enter defaults to Yes)."""
    while True:
        answer = input(prompt).strip().lower()
        if answer in {"", "y", "yes"}:
            return True
        if answer in {"n", "no"}:
            return False
        print("  Invalid input. Please enter 'Y' (or press Enter) to keep, or 'n' to reject.")


def assign_radiopharm_ids(
    df: pd.DataFrame,
    client: httpx.Client,
    interactive: bool = True,
    min_fuzzy_score: float = 0.45,
) -> pd.DataFrame:
    """
    Resolve Radiopharm_ID for all unique tracers in the DataFrame.

    Phase 1: Runs automatic matching (CID -> Exact Tracer_ID -> Exact Synonym) and
             collects all entries that fell back to fuzzy matching.
    Phase 2: Displays the total count of fuzzy matches (y) and interactively prompts
             the user (x/y) to approve or reject each candidate.
    """
    df_out = df.copy()
    cid_cache: dict[str, int | None] = {}

    # Deduplicate by (Tracer_ID, Radionuclide_ID) so identical rows are queried once
    unique_rows = (
        df_out[["Tracer_ID", "Radionuclide_ID", "CID", "Synonyms"]]
        .drop_duplicates(subset=["Tracer_ID", "Radionuclide_ID"])
        .to_dict(orient="records")
    )

    resolved_ids: dict[tuple[str, str], str | None] = {}
    fuzzy_queue: list[tuple[tuple[str, str], dict]] = []

    print(f"[INFO] Querying RadioPharm API for {len(unique_rows)} unique tracers...")

    # --- PHASE 1: Automatic matching & fuzzy candidate collection ---
    for idx, row in enumerate(unique_rows, start=1):
        tracer_id = str(row["Tracer_ID"]).strip()
        nuclide = str(row["Radionuclide_ID"]).strip()
        key = (tracer_id, nuclide)

        result = resolve_radiopharm_match(
            tracer_id=tracer_id,
            radionuclide=nuclide,
            client=client,
            cid=row.get("CID"),
            synonyms=row.get("Synonyms"),
            cid_cache=cid_cache,
            min_fuzzy_score=min_fuzzy_score,
        )

        if result["status"] == "matched":
            resolved_ids[key] = result["drug_id"]
            print(
                f"  [{idx}/{len(unique_rows)}] MATCH ({result['method']}): "
                f"{tracer_id} -> {result['drug_id']} ({result['drug_name']})"
            )
        elif result["status"] == "fuzzy":
            fuzzy_queue.append((key, result))
            print(
                f"  [{idx}/{len(unique_rows)}] QUEUED FOR FUZZY REVIEW: "
                f"{tracer_id} -> {result['drug_name']} (score={result['score']:.3f})"
            )
        else:
            resolved_ids[key] = None
            print(f"  [{idx}/{len(unique_rows)}] NO MATCH: {tracer_id}")

    # --- PHASE 2: Interactive verification of fuzzy matches ---
    total_fuzzy = len(fuzzy_queue)
    print("\n" + "=" * 70)
    print(f"FUZZY MATCHING REVIEW: {total_fuzzy} entries require verification.")
    print("=" * 70)

    if total_fuzzy > 0:
        if not interactive:
            print(
                "[INFO] Non-interactive mode enabled: rejecting all unconfirmed "
                "fuzzy matches (Radiopharm_ID will remain empty)."
            )
            for key, _ in fuzzy_queue:
                resolved_ids[key] = None
        else:
            for pos, (key, res) in enumerate(fuzzy_queue, start=1):
                tracer_id, nuclide = key
                drug_id = res["drug_id"]
                drug_name = res["drug_name"]
                link = RADIOPHARM_DRUG_PAGE_URL.format(drug_id=drug_id)

                print(f"\n{tracer_id} ({pos}/{total_fuzzy}) [nuclide: {nuclide}]")
                print(f"  RadioPharm name  : {drug_name} ({drug_id})")
                print(f"  Link             : {link}")
                print(
                    f"  Normalized match : '{res['matched_query_norm']}' "
                    f"<-> '{res['candidate_norm']}'"
                )
                print(f"  Similarity score : {res['score']:.3f} ({res['score'] * 100:.1f}%)")

                if prompt_user_confirmation("  Keep this match? [Y/n]: "):
                    resolved_ids[key] = drug_id
                    print(f"  -> KEPT: {drug_id}")
                else:
                    resolved_ids[key] = None
                    print("  -> REJECTED (Radiopharm_ID left empty)")

    # Map final verified IDs back to the DataFrame
    df_out["Radiopharm_ID"] = [
        resolved_ids.get((str(t).strip(), str(n).strip()))
        for t, n in zip(df_out["Tracer_ID"], df_out["Radionuclide_ID"])
    ]
    return df_out


if __name__ == "__main__":
    main()
