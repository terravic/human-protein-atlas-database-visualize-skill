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

"""RNA-seq transcript abundance (nTPM) versus IHC protein staining concordance engine."""

from __future__ import annotations

import argparse
import html
import json
import logging
import math
from pathlib import Path
import re
import sys
from typing import Any, Dict, List, Optional

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger("visualize_concordance")

LEVEL_SCORES = {
    "high": 3,
    "medium": 2,
    "low": 1,
    "not detected": 0,
}

RNA_HIGH_NTPM = 10.0
PROTEIN_HIGH_SCORE = 2

QUADRANT_CONCORDANT_HIGH = "Concordant High"
QUADRANT_CONCORDANT_LOW = "Concordant Low/Absent"
QUADRANT_REPRESSION = "Potential Translational Repression"
QUADRANT_STABILITY = "High Protein Stability / Secretion"

_QUADRANT_BY_HIGH_FLAGS: Dict[tuple[bool, bool], tuple[str, bool]] = {
    (True, True): (QUADRANT_CONCORDANT_HIGH, True),
    (False, False): (QUADRANT_CONCORDANT_LOW, True),
    (False, True): (QUADRANT_REPRESSION, False),
    (True, False): (QUADRANT_STABILITY, False),
}

_QUADRANT_CARD_SPECS = (
    (QUADRANT_CONCORDANT_HIGH, "var(--text-emerald, #047857)", "[CONCORDANT HIGH] RNA &gt;= 10 nTPM &amp; IHC", "conc-q-high"),
    (QUADRANT_STABILITY, "var(--text-amber, #B45309)", "[STABILITY] High Protein (RNA &lt; 10 nTPM)", "conc-q-stability"),
    (QUADRANT_CONCORDANT_LOW, "var(--text-teal, #0F766E)", "[CONCORDANT LOW] Low / Absent", "conc-q-low"),
    (QUADRANT_REPRESSION, "var(--text-rose, #BE123C)", "[REPRESSION] Potential Translational Repression", "conc-q-repression"),
)

_PAIR_SPLIT_RE = re.compile(r"[;,]")


def _coerce_nonneg_int(val: Any, field_name: str) -> int:
    if val is None:
        return 0
    if isinstance(val, bool):
        raise ValueError(f"Expected non-negative integer for '{field_name}', got bool.")
    if isinstance(val, int):
        if val < 0:
            raise ValueError(f"Expected non-negative integer for '{field_name}', got {val}.")
        return val
    if isinstance(val, str) and val.strip().isdigit():
        return int(val.strip())
    raise ValueError(f"Expected non-negative integer for '{field_name}', got {val!r}.")


def parse_rna_ntpm_map(atlas_entry: Dict[str, Any]) -> Dict[str, float]:
    """Extract per-tissue consensus nTPM values from atlas entry JSON."""
    if not isinstance(atlas_entry, dict):
        raise ValueError("Atlas entry must be a JSON object.")
    raw_rna = atlas_entry.get("RNA tissue specific nTPM")
    raw_pairs: List[tuple[str, Any]] = []
    if isinstance(raw_rna, dict):
        raw_pairs = [(str(k), v) for k, v in raw_rna.items()]
    elif isinstance(raw_rna, str) and raw_rna.strip():
        for pair in _PAIR_SPLIT_RE.split(raw_rna):
            if ":" in pair:
                t_name, val_str = pair.split(":", 1)
                raw_pairs.append((t_name, val_str.strip()))

    ntpm_map: Dict[str, float] = {}
    for tissue_key, raw_val in raw_pairs:
        clean_key = tissue_key.strip().lower()
        if not clean_key or isinstance(raw_val, bool):
            continue
        try:
            num = float(raw_val)
        except (TypeError, ValueError):
            continue
        if math.isfinite(num) and num >= 0.0:
            ntpm_map[clean_key] = num
    return ntpm_map


def evaluate_concordance(
    atlas_entry: Dict[str, Any],
    tissue_ihc: Dict[str, Any],
) -> Dict[str, Any]:
    """Classify tissues into a 2x2 RNA-vs-Protein concordance matrix."""
    if not isinstance(atlas_entry, dict):
        raise ValueError("Atlas entry must be a JSON object.")
    if not isinstance(tissue_ihc, dict):
        raise ValueError("Tissue IHC input must be a JSON object.")
    ntpm_map = parse_rna_ntpm_map(atlas_entry)
    tissues = tissue_ihc.get("tissues", [])
    if not isinstance(tissues, list):
        raise ValueError("Tissue IHC 'tissues' field must be a list.")
    rna_agreement = atlas_entry.get("RNA_protein_agreement")
    rel_from_entry = rna_agreement.get("reliability") if isinstance(rna_agreement, dict) else None
    reliability = (
        rel_from_entry
        or tissue_ihc.get("verification")
        or "Approved"
    )

    quadrants: Dict[str, List[Dict[str, Any]]] = {
        QUADRANT_CONCORDANT_HIGH: [],
        QUADRANT_CONCORDANT_LOW: [],
        QUADRANT_REPRESSION: [],
        QUADRANT_STABILITY: [],
    }
    tissue_points: List[Dict[str, Any]] = []
    discordant_tissues: List[Dict[str, Any]] = []

    deduped_tissues: Dict[str, tuple[str, str, int]] = {}
    for item in tissues:
        if not isinstance(item, dict):
            continue
        raw_tissue = item.get("tissue")
        if raw_tissue is None:
            continue
        t_name = str(raw_tissue).strip()
        if not t_name:
            continue
        t_lower = t_name.lower()
        if t_lower not in ntpm_map:
            continue  # Exclude tissues lacking measured RNA nTPM from concordance scoring
        raw_lvl = item.get("level")
        level = str(raw_lvl).strip() if raw_lvl is not None and str(raw_lvl).strip() else "Not detected"
        score = LEVEL_SCORES.get(level.lower(), 0)
        existing = deduped_tissues.get(t_lower)
        if existing is None or score > existing[2]:
            deduped_tissues[t_lower] = (t_name, level, score)

    for t_lower, (t_name, level, score) in deduped_tissues.items():
        ntpm = round(ntpm_map[t_lower], 2)

        quadrant, is_concordant = _QUADRANT_BY_HIGH_FLAGS[(score >= PROTEIN_HIGH_SCORE, ntpm >= RNA_HIGH_NTPM)]

        point = {
            "tissue": t_name,
            "rna_ntpm": ntpm,
            "protein_level": level,
            "protein_score": score,
            "quadrant": quadrant,
            "concordant": is_concordant,
        }
        quadrants[quadrant].append(point)
        tissue_points.append(point)
        if not is_concordant:
            discordant_tissues.append(point)

    total = len(tissue_points)
    if total == 0:
        concordance_score = 0.0
        classification = "Insufficient RNA/IHC Data"
    else:
        concordant_count = len(quadrants[QUADRANT_CONCORDANT_HIGH]) + len(quadrants[QUADRANT_CONCORDANT_LOW])
        concordance_score = round(concordant_count / total, 2)
        if concordance_score >= 0.75:
            classification = "High Concordance"
        elif concordance_score >= 0.50:
            classification = "Moderate Concordance"
        else:
            classification = "Low Concordance / Post-Transcriptional Regulation"

    return {
        "gene_symbol": atlas_entry.get("Gene") or tissue_ihc.get("gene_symbol", ""),
        "ensembl_id": atlas_entry.get("Ensembl") or tissue_ihc.get("ensembl_id", ""),
        "reliability": reliability,
        "concordance_score": concordance_score,
        "concordance_classification": classification,
        "total_evaluated_tissues": total,
        "quadrant_counts": {k: len(v) for k, v in quadrants.items()},
        "quadrants": quadrants,
        "discordant_tissues": discordant_tissues,
        "tissue_points": tissue_points,
    }


def render_concordance_html(concordance: Dict[str, Any]) -> str:
    """Render a flat single-level bento 2x2 RNA-vs-Protein Concordance Quadrant summary block."""
    if not isinstance(concordance, dict):
        raise ValueError("concordance input must be a JSON object.")
    q_counts = concordance.get("quadrant_counts")
    if q_counts is None:
        q_counts = {}
    if not isinstance(q_counts, dict):
        raise ValueError("concordance 'quadrant_counts' must be a JSON object.")
    raw_score = concordance.get("concordance_score", 0.0)
    if isinstance(raw_score, bool) or raw_score is None:
        raise ValueError("concordance_score must be a finite number in [0.0, 1.0].")
    try:
        score = float(raw_score)
    except (TypeError, ValueError) as exc:
        raise ValueError("concordance_score must be a finite number in [0.0, 1.0].") from exc
    if not math.isfinite(score) or not (0.0 <= score <= 1.0):
        raise ValueError("concordance_score must be a finite number in [0.0, 1.0].")

    cls_label = html.escape(str(concordance.get("concordance_classification", "")), quote=True)
    rel = html.escape(str(concordance.get("reliability", "Approved")), quote=True)
    tiles_html = "\n".join(
        f'    <div class="pt-1">\n'
        f'      <div class="text-xs font-bold uppercase tracking-wider" style="color: {color_var};">{heading}</div>\n'
        f'      <div id="{dom_id}" class="text-2xl font-mono font-semibold mt-1" style="color: var(--text-primary);">'
        f'{_coerce_nonneg_int(q_counts.get(q_key, 0), q_key)} tissues</div>\n'
        f'    </div>'
        for q_key, color_var, heading, dom_id in _QUADRANT_CARD_SPECS
    )

    return f"""<div class="concordance-matrix-card dashboard-card p-5">
  <div class="flex flex-wrap items-center justify-between gap-2 pb-4 border-b" style="border-color: var(--border-color);">
    <div>
      <h3 class="text-base font-bold" style="color: var(--text-primary); margin:0;">RNA-Seq (nTPM) vs. IHC Protein Concordance Matrix</h3>
      <p class="text-xs mt-1" style="color: var(--text-secondary); margin-bottom:0;">HPA Verification Status: <span id="conc-card-reliability" class="font-mono font-semibold" style="color: var(--text-emerald, #047857);">[{rel.upper()}] {rel}</span></p>
    </div>
    <div id="conc-card-score-badge" class="px-3 py-1 rounded text-xs font-mono font-bold" style="border: 1px solid var(--text-emerald, #047857); color: var(--text-emerald, #047857);">
      Concordance Score: {score:.2f} [{cls_label.upper()}]
    </div>
  </div>
  <div class="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4 pt-4">
{tiles_html}
  </div>
</div>"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="visualize_concordance.py",
        description="Evaluate RNA transcript (nTPM) vs. IHC protein staining concordance across tissues.",
    )
    parser.add_argument("--atlas_entry_json", type=str, required=True, help="Path to atlas entry JSON.")
    parser.add_argument("--tissue_ihc_json", type=str, required=True, help="Path to tissue IHC JSON.")
    parser.add_argument("--output_html", type=str, required=True, help="Output path for concordance HTML snippet.")
    parser.add_argument("--output_json", type=str, required=True, help="Output path for concordance summary JSON.")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
        entry_path = Path(args.atlas_entry_json)
        ihc_path = Path(args.tissue_ihc_json)
        try:
            atlas_entry = json.loads(entry_path.read_text(encoding="utf-8-sig"))
        except FileNotFoundError as exc:
            raise FileNotFoundError(f"Atlas entry JSON not found: {entry_path}") from exc
        try:
            tissue_ihc = json.loads(ihc_path.read_text(encoding="utf-8-sig"))
        except FileNotFoundError as exc:
            raise FileNotFoundError(f"Tissue IHC JSON not found: {ihc_path}") from exc

        concordance = evaluate_concordance(atlas_entry, tissue_ihc)
        html_out = render_concordance_html(concordance)

        out_json = Path(args.output_json)
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(concordance, indent=2, allow_nan=False) + "\n", encoding="utf-8")

        out_html = Path(args.output_html)
        out_html.parent.mkdir(parents=True, exist_ok=True)
        out_html.write_text(html_out + "\n", encoding="utf-8")

        logger.info("Saved concordance JSON to %s and HTML snippet to %s", out_json, out_html)
        return 0
    except Exception as exc:
        logger.error("Concordance analysis failed: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
