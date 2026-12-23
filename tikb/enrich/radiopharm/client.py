"""URLs, headers and JSON requests for the RadioPharm API (shared by all RadioPharm steps)."""

import logging

import httpx

API = "https://radiopharm.idrblab.cn/api/radiopharm"
SEARCH_URL = f"{API}/postSearchDrugResult"
DRUG_INFO_URL = f"{API}/getDrugInfo"
DRUG_DESCRIPTION_URL = f"{API}/getDrugDescription"
TARGET_URL = f"{API}/getTarget"
DRUG_PAGE_URL = "https://radiopharm.idrblab.cn/data/drug?id="  # web page, for people

log = logging.getLogger(__name__)

HEADERS = {
    "User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64; rv:160.0) Gecko/20100101 Firefox/160.0",
    "Accept": "application/json, text/plain, */*",
    "Origin": "https://radiopharm.idrblab.cn",
    "Referer": "https://radiopharm.idrblab.cn/search-drug",
}


def new_client() -> httpx.Client:
    return httpx.Client(headers=HEADERS, timeout=20.0, follow_redirects=True)


def get_json(client: httpx.Client, url: str) -> dict | None:
    try:
        response = client.get(url)
        response.raise_for_status()
        data = response.json()
        return data if isinstance(data, dict) else None
    except (httpx.HTTPError, ValueError) as error:
        log.warning("Request failed for %s: %s", url, error)
        return None


def search(client: httpx.Client, keyword: str) -> list[dict]:
    """Full-text search. Each hit has drug_id, drug_name, nuclide_name (e.g. "18F"), ..."""
    try:
        response = client.post(SEARCH_URL, json={"api": "fullText", "keyword": keyword})
        response.raise_for_status()
        data = response.json()
    except (httpx.HTTPError, ValueError) as error:
        log.warning("Search failed for %s: %s", keyword, error)
        return []
    return (data.get("result") or []) if isinstance(data, dict) else []
