# Copyright 2026 Project Contributors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Core CLI client and deterministic offline mock engine for the Human Protein Atlas."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import http.client
import json
import logging
import math
from pathlib import Path
import re
import ssl
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from typing import Any, Dict, List, Optional

try:
    import defusedxml.ElementTree as SAFE_ET  # type: ignore
except ImportError:
    SAFE_ET = ET

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("hpa_cli")

SKILL_DIR = Path(__file__).resolve().parent.parent
SAMPLE_DATA_DIR = SKILL_DIR / "sample_data"

HPA_SEARCH_URL = "https://www.proteinatlas.org/api/search_download.php"
HPA_XML_URL_TEMPLATE = "https://www.proteinatlas.org/{ensembl_id}.xml"
DEFAULT_COLUMNS = "g,eg,gs,gd,up,scl,scml,scal,pc,ccdp,ectissue,rnats,rnatd,rnatss"
ENSEMBL_ID_RE = re.compile(r"^ENSG\d{11}$")
ALLOWED_HPA_HOSTS = frozenset({"www.proteinatlas.org", "proteinatlas.org"})
MAX_RESPONSE_BYTES = 25 * 1024 * 1024
XML_DANGEROUS_DECL_RE = re.compile(r"<!\s*(?:DOCTYPE|ENTITY)\b", re.IGNORECASE)

MOCK_GENE_MAP: Dict[str, str] = {
    "TP53": "ENSG00000141510",
    "P53": "ENSG00000141510",
    "ERBB2": "ENSG00000141736",
    "HER2": "ENSG00000141736",
}

# Maps Ensembl ID -> (canonical symbol, sample_data fixture prefix)
_MOCK_PROFILES: Dict[str, tuple[str, str]] = {
    "ENSG00000141510": ("TP53", "tp53"),
    "ENSG00000141736": ("ERBB2", "erbb2"),
}


def resolve_workspace_root() -> Path:
    """Identify the workspace root directory across root or nested skill invocations."""
    if SKILL_DIR.name == "human_protein_atlas_database_visualize" and SKILL_DIR.parent.name == "skills":
        return SKILL_DIR.parent.parent
    return SKILL_DIR


def verify_license_guard() -> Path:
    """Verify or create the mandatory HPA CC BY-SA 4.0 license notification file."""
    workspace_root = resolve_workspace_root()
    license_dir = workspace_root / ".licenses"
    primary_license_file = license_dir / "human_protein_atlas_database_visualize_LICENSE.txt"
    fallback_license_file = license_dir / "human_protein_atlas_database_LICENSE.txt"

    if primary_license_file.exists():
        return primary_license_file

    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    notice_text = (
        "Notification: Please check the Human Protein Atlas terms of use and licensing at "
        "https://www.proteinatlas.org/about/licence. HPA data is freely accessible under "
        "Creative Commons Attribution-ShareAlike 4.0 International (CC BY-SA 4.0).\n"
        f"Timestamp: {timestamp}\n"
    )

    if not fallback_license_file.exists():
        print(
            "NOTICE: Please check the Human Protein Atlas terms of use and licensing at "
            "https://www.proteinatlas.org/about/licence. HPA data is freely accessible under "
            "Creative Commons Attribution-ShareAlike 4.0 International (CC BY-SA 4.0).",
            file=sys.stderr,
        )

    primary_written = False
    try:
        license_dir.mkdir(parents=True, exist_ok=True)
        primary_license_file.write_text(notice_text, encoding="utf-8")
        primary_written = True
    except OSError as exc:
        logger.warning("Could not write license guard file at %s: %s", primary_license_file, exc)

    # Also ensure CWD .licenses exists if running from a separate working directory
    cwd_license_dir = Path.cwd() / ".licenses"
    cwd_license_file = cwd_license_dir / "human_protein_atlas_database_visualize_LICENSE.txt"
    try:
        if cwd_license_file.resolve() != primary_license_file.resolve() and not cwd_license_file.exists():
            cwd_license_dir.mkdir(parents=True, exist_ok=True)
            cwd_license_file.write_text(notice_text, encoding="utf-8")
            if not primary_written:
                return cwd_license_file
    except OSError:
        pass

    return primary_license_file


def _validate_ensembl_id(ensembl_id: str) -> str:
    """Validate canonical human Ensembl gene ID format (ENSG followed by 11 digits)."""
    clean_id = (ensembl_id or "").strip().upper()
    if not ENSEMBL_ID_RE.match(clean_id):
        raise ValueError(
            f"Invalid Ensembl ID '{ensembl_id}'. Expected canonical format 'ENSG' followed by 11 digits."
        )
    return clean_id


def _validate_hpa_url(url: str) -> str:
    """Ensure outbound HTTP calls use HTTPS and target allowlisted Human Protein Atlas hosts."""
    parsed = urllib.parse.urlparse(url)
    hostname = (parsed.hostname or "").lower()
    port = parsed.port
    if (
        parsed.scheme != "https"
        or hostname not in ALLOWED_HPA_HOSTS
        or port not in (None, 443)
        or parsed.username is not None
        or parsed.password is not None
    ):
        raise ValueError(
            f"Disallowed target URL '{url}'. Only HTTPS requests to proteinatlas.org are permitted."
        )
    return url


class _ValidatedRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Re-validate every HTTP redirect target against the HPA HTTPS host allowlist."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        resolved = urllib.parse.urljoin(req.full_url, newurl)
        _validate_hpa_url(resolved)
        return super().redirect_request(req, fp, code, msg, headers, resolved)


class RateLimitedHttpClient:
    """HTTP client enforcing 2.0 QPS rate limiting over verified HTTPS."""

    def __init__(self, qps: float = 2.0) -> None:
        if isinstance(qps, bool) or not isinstance(qps, (int, float)) or not math.isfinite(qps) or qps <= 0:
            raise ValueError(f"Invalid qps '{qps}'. Must be a finite positive number.")
        self.min_interval = 1.0 / max(float(qps), 0.1)
        self._last_request_ts = 0.0
        self._ssl_context = ssl.create_default_context()
        self._opener = self._build_safe_opener()

    def _build_safe_opener(self) -> urllib.request.OpenerDirector:
        """Build an HTTPS-only opener that re-validates redirects and ignores ambient proxies."""
        opener = urllib.request.OpenerDirector()
        for handler in (
            urllib.request.HTTPSHandler(context=self._ssl_context),
            _ValidatedRedirectHandler(),
            urllib.request.HTTPDefaultErrorHandler(),
            urllib.request.HTTPErrorProcessor(),
            urllib.request.UnknownHandler(),
        ):
            opener.add_handler(handler)
        return opener

    def _throttle(self) -> None:
        elapsed = time.monotonic() - self._last_request_ts
        if elapsed < self.min_interval:
            time.sleep(self.min_interval - elapsed)
        self._last_request_ts = time.monotonic()

    def get_text(self, url: str, timeout: float = 20.0, retries: int = 3) -> str:
        """Execute a rate-limited HTTPS GET request with exponential backoff."""
        if isinstance(retries, bool) or not isinstance(retries, int) or retries < 1:
            raise ValueError(f"Invalid retries '{retries}'. Must be an integer >= 1.")
        if isinstance(timeout, bool) or not isinstance(timeout, (int, float)) or not math.isfinite(timeout) or timeout <= 0:
            raise ValueError(f"Invalid timeout '{timeout}'. Must be a finite positive number.")

        verify_license_guard()
        safe_url = _validate_hpa_url(url)
        last_err: Optional[Exception] = None
        for attempt in range(retries):
            self._throttle()
            try:
                req = urllib.request.Request(
                    safe_url,
                    headers={
                        "User-Agent": "human-protein-atlas-database-visualize/1.0 (Apache-2.0; Scientific Research)"
                    },
                )
                with self._opener.open(req, timeout=timeout) as resp:
                    raw_bytes = resp.read(MAX_RESPONSE_BYTES + 1)
                    if len(raw_bytes) > MAX_RESPONSE_BYTES:
                        raise ValueError(
                            f"Response from {safe_url} exceeded maximum allowed size of {MAX_RESPONSE_BYTES} bytes."
                        )
                    return raw_bytes.decode("utf-8-sig")
            except (urllib.error.URLError, TimeoutError, http.client.HTTPException, OSError) as exc:
                if isinstance(exc, urllib.error.HTTPError):
                    try:
                        exc.close()
                    except Exception:
                        pass
                    if 400 <= exc.code < 500 and exc.code != 429:
                        raise RuntimeError(
                            f"HTTP {exc.code} retrieving URL {safe_url}: {exc}. "
                            "Use --mock for offline deterministic execution."
                        ) from exc
                last_err = exc
                logger.warning("Request to %s failed (attempt %d/%d): %s", safe_url, attempt + 1, retries, exc)
                if attempt < retries - 1:
                    time.sleep((2 ** attempt) * 0.5)
        raise RuntimeError(
            f"Failed to retrieve URL {safe_url} after {retries} attempts: {last_err}. "
            "Use --mock for offline deterministic execution."
        )


def _load_sample_fixture(filename: str) -> Dict[str, Any]:
    fixture_path = SAMPLE_DATA_DIR / filename
    try:
        return json.loads(fixture_path.read_text(encoding="utf-8-sig"))
    except FileNotFoundError as exc:
        raise FileNotFoundError(f"Required sample fixture not found: {fixture_path}") from exc


def _resolve_mock_profile(identifier: str) -> tuple[str, str]:
    clean = identifier.strip().upper()
    ensembl_id = MOCK_GENE_MAP.get(clean, clean)
    profile = _MOCK_PROFILES.get(ensembl_id)
    if profile is not None:
        return profile
    raise ValueError(
        f"No offline mock fixture available for '{identifier}'. "
        "Supported mock targets: TP53 (ENSG00000141510), ERBB2/HER2 (ENSG00000141736)."
    )


def _select_mock_prefix(identifier: str) -> str:
    return _resolve_mock_profile(identifier)[1]


def _query_hpa_search(
    search: str,
    columns: str,
    client: Optional[RateLimitedHttpClient] = None,
) -> Any:
    """Execute a live HPA search_download.php JSON query."""
    http = client or RateLimitedHttpClient(qps=2.0)
    params = urllib.parse.urlencode({
        "search": search,
        "format": "json",
        "columns": columns,
        "compress": "no",
    })
    return json.loads(http.get_text(f"{HPA_SEARCH_URL}?{params}"))


def _parse_tissues_arg(raw_tissues: Optional[str]) -> Optional[List[str]]:
    """Parse an explicit comma-separated --tissues CLI argument, failing closed when empty."""
    if raw_tissues is None:
        return None
    parsed = [t.strip() for t in raw_tissues.split(",") if t.strip()]
    if not parsed:
        raise ValueError("--tissues filter must specify at least one non-empty tissue name.")
    return parsed


def _select_live_record(records: Any, ensembl_id: str) -> Optional[Dict[str, Any]]:
    """Select the dict record whose Ensembl ID matches the requested canonical ID."""
    if not isinstance(records, list):
        return None
    for item in records:
        if isinstance(item, dict) and str(item.get("Ensembl", "")).strip().upper() == ensembl_id:
            return item
    return None


def resolve_ensembl_id(gene_symbol: str, mock: bool = False, client: Optional[RateLimitedHttpClient] = None) -> Dict[str, Any]:
    """Resolve an HGNC gene symbol to its canonical Ensembl gene ID."""
    verify_license_guard()
    symbol = (gene_symbol or "").strip().upper()
    if not symbol:
        raise ValueError("Gene symbol must be a non-empty string.")

    if ENSEMBL_ID_RE.match(symbol):
        canonical_symbol = _resolve_mock_profile(symbol)[0] if mock else symbol
        return {
            "gene_symbol": canonical_symbol,
            "ensembl_id": symbol,
            "resolved": True,
            "mode": "mock" if mock else "direct",
        }

    if mock:
        if symbol not in MOCK_GENE_MAP:
            raise ValueError(
                f"Unrecognized gene symbol '{symbol}' in mock registry. "
                f"Supported mock symbols: {', '.join(sorted(MOCK_GENE_MAP.keys()))}"
            )
        ensembl_id = MOCK_GENE_MAP[symbol]
        canonical_symbol = _MOCK_PROFILES[ensembl_id][0]
        return {
            "gene_symbol": canonical_symbol,
            "ensembl_id": ensembl_id,
            "resolved": True,
            "mode": "mock",
        }

    records = _query_hpa_search(symbol, "g,eg,gs,gd,up", client=client)
    dict_records = [item for item in records if isinstance(item, dict)] if isinstance(records, list) else []
    if not dict_records:
        raise ValueError(f"No Human Protein Atlas entry found for gene symbol '{symbol}'.")

    # Prefer exact match on Gene column
    selected = dict_records[0]
    for item in dict_records:
        if str(item.get("Gene", "")).strip().upper() == symbol:
            selected = item
            break

    resolved_ensembl = _validate_ensembl_id(str(selected.get("Ensembl", "")))
    raw_gene = selected.get("Gene")
    gene_name = raw_gene.strip() if isinstance(raw_gene, str) and raw_gene.strip() else symbol
    return {
        "gene_symbol": gene_name,
        "ensembl_id": resolved_ensembl,
        "uniprot_id": str(selected.get("Uniprot", "") or ""),
        "gene_description": str(selected.get("Gene description", "") or ""),
        "resolved": True,
        "mode": "live",
    }


def get_tissue_expression(
    ensembl_id: str,
    tissues: Optional[List[str]] = None,
    mock: bool = False,
    client: Optional[RateLimitedHttpClient] = None,
) -> Dict[str, Any]:
    """Retrieve normal human tissue immunohistochemistry (IHC) expression levels."""
    verify_license_guard()
    clean_id = _validate_ensembl_id(ensembl_id)

    if mock:
        prefix = _select_mock_prefix(clean_id)
        data = _load_sample_fixture(f"{prefix}_tissue_ihc.json")
        data["ensembl_id"] = clean_id
    else:
        http = client or RateLimitedHttpClient(qps=2.0)
        encoded_id = urllib.parse.quote(clean_id, safe="")
        xml_text = http.get_text(HPA_XML_URL_TEMPLATE.format(ensembl_id=encoded_id))
        data = _parse_xml_tissue_expression(xml_text, clean_id)

    if tissues is not None:
        allowed = {str(t).strip().lower() for t in tissues if t is not None and str(t).strip()}
        if not allowed:
            raise ValueError("Tissue filter must specify at least one non-empty tissue name.")
        filtered = [
            entry for entry in data.get("tissues", [])
            if str(entry.get("tissue", "")).strip().lower() in allowed
        ]
        if not filtered:
            raise ValueError(f"No tissues matched filter: {', '.join(sorted(allowed))}.")
        data = dict(data)
        data["tissues"] = filtered

    return data


def _find_xml_text(node: ET.Element, *paths: str, default: str = "") -> str:
    """Return stripped text of the first matching XML child path, or default."""
    for path in paths:
        el = node.find(path)
        if el is not None and el.text and el.text.strip():
            return el.text.strip()
    return default


_IHC_LEVEL_RANK: Dict[str, int] = {
    "high": 3,
    "medium": 2,
    "low": 1,
    "not detected": 0,
}


def _parse_xml_tissue_expression(xml_text: str, ensembl_id: str) -> Dict[str, Any]:
    """Parse <tissueExpression technology='IHC'> and <verification> from HPA XML safely."""
    # UTF-8 encodes each code point in 1..4 bytes, so skip full encode outside the boundary band.
    if len(xml_text) > MAX_RESPONSE_BYTES or (
        len(xml_text) > MAX_RESPONSE_BYTES // 4
        and len(xml_text.encode("utf-8", errors="ignore")) > MAX_RESPONSE_BYTES
    ):
        raise ValueError(f"XML payload exceeds maximum allowed size of {MAX_RESPONSE_BYTES} bytes.")
    if XML_DANGEROUS_DECL_RE.search(xml_text):
        raise ValueError("XML payload contains disallowed DTD or ENTITY declarations.")

    root = SAFE_ET.fromstring(xml_text)
    gene_symbol = _find_xml_text(root, "./entry/name", ".//entry/name", ".//name", default=ensembl_id)

    blocks = (
        root.findall("./entry/tissueExpression[@technology='IHC'][@assayType='tissue']")
        or root.findall(".//entry/tissueExpression[@technology='IHC'][@assayType='tissue']")
        or root.findall(".//tissueExpression[@technology='IHC'][@assayType='tissue']")
        or root.findall(".//tissueExpression[@technology='IHC']")
    )

    verification = "Uncertain"
    for block in blocks:
        ver_text = _find_xml_text(block, "verification")
        if ver_text:
            verification = ver_text.capitalize()
            break

    tissue_map: Dict[str, tuple[int, Dict[str, str]]] = {}
    for block in blocks:
        for data_el in block.findall("data"):
            tissue_name = _find_xml_text(data_el, "tissue").lower()
            if not tissue_name:
                continue
            direct_level = _find_xml_text(data_el, "./level[@type='expression']", "./level")
            cell_els = data_el.findall("./tissueCell")
            best_score = -1
            best_level = "Not detected"
            best_cell = _find_xml_text(data_el, ".//tissueCell/cellType", default="glandular cells")

            if direct_level:
                best_level = direct_level.capitalize()
                best_score = _IHC_LEVEL_RANK.get(best_level.lower(), 0)
            elif cell_els:
                for cell_el in cell_els:
                    c_lvl = _find_xml_text(cell_el, "./level[@type='expression']", "./level")
                    c_val = c_lvl.capitalize() if c_lvl else "Not detected"
                    c_score = _IHC_LEVEL_RANK.get(c_val.lower(), 0)
                    if c_score > best_score:
                        best_score = c_score
                        best_level = c_val
                        best_cell = _find_xml_text(cell_el, "./cellType", default=best_cell)
            else:
                fallback_lvl = _find_xml_text(data_el, ".//level[@type='expression']", ".//level")
                best_level = fallback_lvl.capitalize() if fallback_lvl else "Not detected"
                best_score = _IHC_LEVEL_RANK.get(best_level.lower(), 0)

            existing = tissue_map.get(tissue_name)
            if existing is None or best_score > existing[0]:
                tissue_map[tissue_name] = (
                    best_score,
                    {
                        "tissue": tissue_name,
                        "level": best_level,
                        "cell_type": best_cell,
                    },
                )

    return {
        "ensembl_id": ensembl_id,
        "gene_symbol": gene_symbol,
        "technology": "IHC",
        "verification": verification,
        "tissues": [entry for _, entry in tissue_map.values()],
    }


def get_subcellular_location(
    ensembl_id: str,
    mock: bool = False,
    client: Optional[RateLimitedHttpClient] = None,
) -> Dict[str, Any]:
    """Retrieve subcellular organelle localization arrays (main and additional)."""
    verify_license_guard()
    clean_id = _validate_ensembl_id(ensembl_id)

    if mock:
        prefix = _select_mock_prefix(clean_id)
        data = _load_sample_fixture(f"{prefix}_subcellular.json")
        data["ensembl_id"] = clean_id
        return data

    records = _query_hpa_search(clean_id, "g,eg,scl,scml,scal", client=client)
    rec = _select_live_record(records, clean_id)
    if rec is None:
        return {
            "ensembl_id": clean_id,
            "gene_symbol": clean_id,
            "reliability": "Uncertain",
            "locations_all": [],
            "main_locations": [],
            "additional_locations": [],
        }

    main_locs = _normalize_list_field(rec.get("Subcellular main location"))
    add_locs = _normalize_list_field(rec.get("Subcellular additional location"))
    all_locs = _normalize_list_field(rec.get("Subcellular location"))
    if not all_locs:
        all_locs = list(dict.fromkeys(main_locs + add_locs))

    reliability = str(
        rec.get("Reliability (IF)") or rec.get("Reliability (IH)") or rec.get("Reliability") or "Uncertain"
    ).strip() or "Uncertain"

    raw_gene = rec.get("Gene")
    gene_name = raw_gene.strip() if isinstance(raw_gene, str) and raw_gene.strip() else clean_id
    return {
        "ensembl_id": clean_id,
        "gene_symbol": gene_name,
        "reliability": reliability,
        "locations_all": all_locs,
        "main_locations": main_locs,
        "additional_locations": add_locs,
    }


def _normalize_list_field(val: Any) -> List[str]:
    if isinstance(val, list):
        return [str(v).strip() for v in val if v is not None and str(v).strip()]
    if isinstance(val, str) and val.strip():
        return [part.strip() for part in re.split(r"[;,]", val) if part.strip()]
    return []


def get_atlas_entry(
    ensembl_id: str,
    mock: bool = False,
    client: Optional[RateLimitedHttpClient] = None,
) -> Dict[str, Any]:
    """Retrieve full multi-column HPA atlas metadata entry and verification status."""
    verify_license_guard()
    clean_id = _validate_ensembl_id(ensembl_id)

    if mock:
        prefix = _select_mock_prefix(clean_id)
        data = _load_sample_fixture(f"{prefix}_entry.json")
        data["Ensembl"] = clean_id
        return data

    records = _query_hpa_search(clean_id, DEFAULT_COLUMNS, client=client)
    rec = _select_live_record(records, clean_id)
    if rec is None:
        raise ValueError(f"No matching HPA atlas record returned for Ensembl ID '{clean_id}'.")

    entry = dict(rec)
    entry["Subcellular location"] = _normalize_list_field(entry.get("Subcellular location"))
    entry["Subcellular main location"] = _normalize_list_field(entry.get("Subcellular main location"))
    entry["Subcellular additional location"] = _normalize_list_field(entry.get("Subcellular additional location"))
    entry["Gene synonym"] = _normalize_list_field(entry.get("Gene synonym"))
    reliability = str(
        entry.get("Reliability (IH)") or entry.get("Reliability (IF)") or entry.get("Reliability") or "Uncertain"
    ).strip() or "Uncertain"
    if not isinstance(entry.get("RNA_protein_agreement"), dict):
        entry["RNA_protein_agreement"] = {
            "reliability": reliability,
            "description": "Consistency evaluated across HPA normal tissues",
        }
    return entry


def search_hpa(
    query: str,
    mock: bool = False,
    client: Optional[RateLimitedHttpClient] = None,
) -> List[Dict[str, Any]]:
    """Execute complex HPA field queries across genes and tissues."""
    verify_license_guard()
    clean_query = (query or "").strip()
    if not clean_query:
        raise ValueError("Search query (--query) must be a non-empty string.")

    if mock:
        q_lower = clean_query.lower()
        if "erbb2" in q_lower or "her2" in q_lower or "membrane" in q_lower:
            return [_load_sample_fixture("erbb2_entry.json")]
        if "tp53" in q_lower or "p53" in q_lower or "nucleoplasm" in q_lower:
            return [_load_sample_fixture("tp53_entry.json")]
        return [
            _load_sample_fixture("tp53_entry.json"),
            _load_sample_fixture("erbb2_entry.json"),
        ]

    records = _query_hpa_search(clean_query, DEFAULT_COLUMNS, client=client)
    return [r for r in records if isinstance(r, dict)] if isinstance(records, list) else []


def _write_output(payload: Any, output_path: Optional[str]) -> None:
    serialized = json.dumps(payload, indent=2, allow_nan=False)
    if output_path:
        target = Path(output_path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(serialized + "\n", encoding="utf-8")
        logger.info("Wrote output JSON to %s", target)
    else:
        print(serialized)


def build_parser() -> argparse.ArgumentParser:
    """Construct CLI argument parser supporting all 5 subcommands and --mock."""
    common_root = argparse.ArgumentParser(add_help=False)
    common_root.add_argument("--output", "-o", type=str, default=None, help="Output file path for JSON result.")
    common_root.add_argument("--mock", action="store_true", help="Run offline using deterministic fixtures in sample_data/.")

    common_sub = argparse.ArgumentParser(add_help=False)
    common_sub.add_argument("--output", "-o", type=str, default=argparse.SUPPRESS, help="Output file path for JSON result.")
    common_sub.add_argument("--mock", action="store_true", default=argparse.SUPPRESS, help="Run offline using deterministic fixtures in sample_data/.")

    parser = argparse.ArgumentParser(
        prog="hpa_cli.py",
        description="Human Protein Atlas CLI client with rate-limiting and offline mock engine.",
        parents=[common_root],
    )
    subparsers = parser.add_subparsers(dest="subcommand", required=True)

    p_resolve = subparsers.add_parser("resolve-ensembl-id", parents=[common_sub], help="Resolve gene symbol to Ensembl ID.")
    p_resolve.add_argument("gene_symbol", type=str, help="HGNC gene symbol (e.g., TP53, ERBB2).")

    p_tissue = subparsers.add_parser("get-tissue-expression", parents=[common_sub], help="Fetch normal tissue IHC levels.")
    p_tissue.add_argument("ensembl_id", type=str, help="Ensembl gene ID (e.g., ENSG00000141510).")
    p_tissue.add_argument("--tissues", "-t", type=str, default=None, help="Comma-separated tissue filter list.")

    p_subcell = subparsers.add_parser("get-subcellular-location", parents=[common_sub], help="Fetch subcellular locations.")
    p_subcell.add_argument("ensembl_id", type=str, help="Ensembl gene ID (e.g., ENSG00000141510).")

    p_entry = subparsers.add_parser("get-atlas-entry", parents=[common_sub], help="Fetch full HPA atlas entry metadata.")
    p_entry.add_argument("ensembl_id", type=str, help="Ensembl gene ID (e.g., ENSG00000141510).")

    p_search = subparsers.add_parser("search-hpa", parents=[common_sub], help="Search HPA records by query string.")
    p_search.add_argument("--query", "-q", type=str, required=True, help="HPA search query string.")

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
        cmd = args.subcommand
        if cmd == "resolve-ensembl-id":
            result = resolve_ensembl_id(args.gene_symbol, mock=args.mock)
        elif cmd == "get-tissue-expression":
            tissue_list = _parse_tissues_arg(args.tissues)
            result = get_tissue_expression(args.ensembl_id, tissues=tissue_list, mock=args.mock)
        elif cmd == "get-subcellular-location":
            result = get_subcellular_location(args.ensembl_id, mock=args.mock)
        elif cmd == "get-atlas-entry":
            result = get_atlas_entry(args.ensembl_id, mock=args.mock)
        elif cmd == "search-hpa":
            result = search_hpa(args.query, mock=args.mock)
        else:
            parser.error(f"Unknown subcommand: {cmd}")

        _write_output(result, args.output)
        return 0
    except ValueError as exc:
        logger.error("Validation error: %s", exc)
        return 1
    except FileNotFoundError as exc:
        logger.error("File error: %s", exc)
        return 1
    except RuntimeError as exc:
        logger.error("Network/Runtime error: %s", exc)
        return 2
    except Exception as exc:  # pragma: no cover
        logger.error("Unexpected error: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
