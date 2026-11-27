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

"""Security, input validation, WCAG 2.2 AA accessibility, and hygiene regression tests."""

from __future__ import annotations

import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import unittest

PROJECT_ROOT = Path(__file__).resolve().parent.parent
NESTED_SKILL_DIR = PROJECT_ROOT / "skills" / "human_protein_atlas_database_visualize"
SCRIPTS_DIR = PROJECT_ROOT / "scripts"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import generate_dashboard as gd  # noqa: E402
import hpa_cli  # noqa: E402
import visualize_subcellular as vs  # noqa: E402


def _relative_luminance(hex_color: str) -> float:
    clean = hex_color.lstrip("#")
    channels = [int(clean[i : i + 2], 16) / 255.0 for i in (0, 2, 4)]
    linear = [
        c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
        for c in channels
    ]
    return 0.2126 * linear[0] + 0.7152 * linear[1] + 0.0722 * linear[2]


def _contrast_ratio(fg_hex: str, bg_hex: str) -> float:
    l1 = _relative_luminance(fg_hex)
    l2 = _relative_luminance(bg_hex)
    lighter, darker = (l1, l2) if l1 >= l2 else (l2, l1)
    return (lighter + 0.05) / (darker + 0.05)


class TestSecurityControls(unittest.TestCase):
    """Verify injection defenses, transport allowlists, XML guards, and CSP isolation."""

    def test_strict_ensembl_id_validation_rejects_traversal_and_malformed_ids(self) -> None:
        """Ensembl ID validators must reject path traversal, query injection, and wrong lengths."""
        invalid_ids = [
            "",
            "ENSG",
            "ENSG12345",
            "ENSG00000141510/../../etc/passwd",
            "ENSG00000141510?foo=bar",
            "ENSG00000141510#frag",
            "ENSG000001415100",
            "TP53",
        ]
        for bad_id in invalid_ids:
            with self.assertRaises(ValueError, msg=f"Should reject {bad_id!r}"):
                hpa_cli.get_tissue_expression(bad_id, mock=True)
            with self.assertRaises(ValueError, msg=f"Should reject {bad_id!r}"):
                hpa_cli.get_subcellular_location(bad_id, mock=True)
            with self.assertRaises(ValueError, msg=f"Should reject {bad_id!r}"):
                hpa_cli.get_atlas_entry(bad_id, mock=True)

    def test_http_client_enforces_https_and_hpa_host_allowlist(self) -> None:
        """RateLimitedHttpClient must reject non-HTTPS schemes and non-HPA hostnames."""
        client = hpa_cli.RateLimitedHttpClient(qps=10.0)
        disallowed_urls = [
            "http://www.proteinatlas.org/ENSG00000141510.xml",
            "https://example.org/ENSG00000141510.xml",
            "https://proteinatlas.org.evil.example/ENSG00000141510.xml",
            "file:///etc/passwd",
        ]
        for bad_url in disallowed_urls:
            with self.assertRaises(ValueError, msg=f"Should reject URL {bad_url}"):
                client.get_text(bad_url)

    def test_xml_parser_rejects_doctype_and_entity_declarations(self) -> None:
        """XML parser must block DTD and entity declarations to prevent entity expansion DoS."""
        xxe_payload = (
            '<?xml version="1.0"?>'
            '<!DOCTYPE foo [<!ENTITY xxe "boom">]>'
            "<proteinAtlas><entry><name>&xxe;</name></entry></proteinAtlas>"
        )
        with self.assertRaises(ValueError):
            hpa_cli._parse_xml_tissue_expression(xxe_payload, "ENSG00000141510")

    def test_json_script_tag_breakout_escaping(self) -> None:
        """Embedded JSON islands must escape </script> and HTML meta-characters."""
        entry = hpa_cli.get_atlas_entry("ENSG00000141510", mock=True)
        entry["Gene description"] = "</script><script>alert(1)</script> & test"
        sub = hpa_cli.get_subcellular_location("ENSG00000141510", mock=True)
        ihc = hpa_cli.get_tissue_expression("ENSG00000141510", mock=True)
        payload = gd.build_dashboard_payload("TP53", entry, sub, ihc)
        rendered = gd.render_dashboard_html(payload)

        self.assertNotIn("</script><script>alert(1)</script>", rendered)
        self.assertIn("\\u003c/script\\u003e\\u003cscript\\u003ealert(1)\\u003c/script\\u003e", rendered)

        match = re.search(
            r'<script id="hpa-dashboard-data" type="application/json">\s*(.*?)\s*</script>',
            rendered,
            flags=re.DOTALL,
        )
        self.assertIsNotNone(match)
        parsed = json.loads(match.group(1))
        self.assertEqual(parsed["gene_description"], "</script><script>alert(1)</script> & test")

    def test_subcellular_svg_sanitizes_untrusted_location_names(self) -> None:
        """Unmapped location names with HTML quotes must not inject SVG attributes."""
        raw = {
            "ensembl_id": "ENSG00000141510",
            "gene_symbol": "TP53",
            "main_locations": ['Nucleoplasm" onclick="alert(1)'],
            "additional_locations": [],
        }
        enriched = vs.enrich_subcellular_data(raw)
        svg_id = enriched["active_organelle_ids"][0]
        self.assertRegex(svg_id, r"^cell-organelle-[a-z0-9_-]+$")
        svg_html = vs.render_subcellular_svg(enriched)
        self.assertNotIn('onclick="alert(1)"', svg_html)

    def test_dashboard_csp_meta_policy_and_zero_external_assets(self) -> None:
        """Compiled dashboard.html must include a restrictive CSP and zero third-party URLs."""
        html_text = (PROJECT_ROOT / "dashboard.html").read_text(encoding="utf-8")
        self.assertIn('http-equiv="Content-Security-Policy"', html_text)
        self.assertIn("default-src 'none'", html_text)
        self.assertIn("font-src 'self' data:", html_text)
        self.assertIn("connect-src 'self'", html_text)
        self.assertIn("object-src 'none'", html_text)

        blocked_hosts = [
            "fonts." + "googleapis.com",
            "fonts." + "gstatic.com",
            "cdn." + "jsdelivr.net",
            "cdnjs." + "cloudflare.com",
            "unpkg." + "com",
        ]
        for host in blocked_hosts:
            self.assertNotIn(host, html_text.lower())

    def test_embedded_js_syntax_and_sanitization_helpers_via_node(self) -> None:
        """Validate generated dashboard JS syntax and runtime behavior of security helpers."""
        if shutil.which("node") is None:
            self.skipTest("node runtime not installed")

        html_text = (PROJECT_ROOT / "dashboard.html").read_text(encoding="utf-8")
        scripts = re.findall(r"<script(?![^>]*application/json)[^>]*>(.*?)</script>", html_text, flags=re.DOTALL)
        self.assertEqual(len(scripts), 1)
        js_code = scripts[0]

        harness = (
            "const vm = require('vm');\n"
            "const fakeDoc = {\n"
            "  getElementById: (id) => ({ textContent: id === 'hpa-dashboard-data' ? '{}' : '{}' }),\n"
            "  addEventListener: () => {},\n"
            "  documentElement: { setAttribute: () => {}, getAttribute: () => 'dark', classList: { toggle: () => {} } },\n"
            "};\n"
            "const ctx = {\n"
            "  document: fakeDoc,\n"
            "  window: { location: { origin: 'https://local.test', protocol: 'file:' } },\n"
            "  URL,\n"
            "  Set, Object, Array, Number, String, Math, JSON, Date, RegExp,\n"
            "};\n"
            "vm.createContext(ctx);\n"
            f"vm.runInContext({json.dumps(js_code)}, ctx);\n"
            "const assert = require('assert');\n"
            "assert.strictEqual(ctx.escapeHtml('<img src=x onerror=\"1\">'), '&lt;img src=x onerror=&quot;1&quot;&gt;');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell('=CMD()'), '\"\\'=CMD()\"');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell('+1+1'), '\"\\'+1+1\"');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell('a\"b'), '\"a\"\"b\"');\n"
            "assert.strictEqual(ctx.sanitizeFilenameSegment('../TP53;rm'), '___TP53_rm');\n"
            "assert.strictEqual(ctx.resolveSameOriginSseUrl('/events'), '/events');\n"
            "assert.strictEqual(ctx.resolveSameOriginSseUrl('https://evil.example/events'), null);\n"
            "const badProto = JSON.parse('{\"gene_symbol\":\"TP53\",\"ensembl_id\":\"ENSG00000141510\",\"tissue_ihc_summary\":{},\"__proto__\":{\"polluted\":true}}');\n"
            "assert.strictEqual(ctx.validateDashboardPayload(badProto), false);\n"
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'ENSG00000141510',tissue_ihc_summary:{}}), true);\n"
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'BAD',tissue_ihc_summary:{}}), false);\n"
        )
        proc = subprocess.run(["node", "-e", harness], capture_output=True, text=True, check=False)
        self.assertEqual(proc.returncode, 0, f"Node helper tests failed: {proc.stderr}")


class TestAccessibilityAndHygiene(unittest.TestCase):
    """Verify WCAG 2.2 AA contrast, landmarks, ARIA semantics, legal drafts, and mirror parity."""

    def test_wcag_landmarks_aria_tabs_focus_and_reduced_motion(self) -> None:
        """Dashboard HTML must satisfy WCAG 2.2 AA semantic structure and keyboard requirements."""
        html_text = (PROJECT_ROOT / "dashboard.html").read_text(encoding="utf-8")
        for required_snippet in [
            'class="skip-link"',
            "<header",
            '<nav class="dashboard-card',
            'role="tablist"',
            'role="tab"',
            'aria-selected="true"',
            'role="tabpanel"',
            '<main id="main-content"',
            "<footer",
            ":focus-visible",
            "prefers-reduced-motion: reduce",
            'class="sr-only"',
            'aria-label="Search tissue, organ system, Uberon ID, or IHC level"',
        ]:
            self.assertIn(required_snippet, html_text, f"Missing WCAG requirement: {required_snippet}")

        self.assertEqual(len(re.findall(r"<h1\b", html_text)), 1, "Page must contain exactly one <h1>")
        self.assertNotIn("overflow-x-auto: auto;", html_text)

    def test_wcag_22_aa_color_contrast_ratios(self) -> None:
        """All Light and Dark mode text and UI control color pairs must satisfy WCAG 2.2 AA."""
        text_pairs = [
            ("#1C1917", "#FFFFFF"),
            ("#1C1917", "#FAFAF9"),
            ("#57534E", "#FFFFFF"),
            ("#57534E", "#FAFAF9"),
            ("#0F766E", "#FFFFFF"),
            ("#FFFFFF", "#0F766E"),
            ("#047857", "#FFFFFF"),
            ("#B45309", "#FFFFFF"),
            ("#4F46E5", "#FFFFFF"),
            ("#BE123C", "#FFFFFF"),
            ("#FFFFFF", "#4F46E5"),
            ("#FFFFFF", "#E11D48"),
            ("#ECE8E2", "#16171D"),
            ("#ECE8E2", "#0D0E11"),
            ("#9A9895", "#16171D"),
            ("#2DD4BF", "#16171D"),
            ("#34D399", "#16171D"),
            ("#FBBF24", "#16171D"),
            ("#818CF8", "#16171D"),
            ("#FB7185", "#16171D"),
        ]
        for fg, bg in text_pairs:
            ratio = _contrast_ratio(fg, bg)
            self.assertGreaterEqual(ratio, 4.5, f"Text contrast {fg} on {bg} is {ratio:.2f}:1 (< 4.5:1)")

        ui_pairs = [
            ("#76726D", "#FFFFFF"),
            ("#76726D", "#FAFAF9"),
            ("#6B6E7B", "#16171D"),
            ("#6B6E7B", "#0D0E11"),
            ("#0F766E", "#FFFFFF"),
            ("#2DD4BF", "#16171D"),
        ]
        for fg, bg in ui_pairs:
            ratio = _contrast_ratio(fg, bg)
            self.assertGreaterEqual(ratio, 3.0, f"UI control contrast {fg} on {bg} is {ratio:.2f}:1 (< 3.0:1)")

    def test_legal_templates_marked_draft_for_legal_review(self) -> None:
        """All draft legal templates must exist and carry explicit legal review disclaimers."""
        for fname in ("privacy.md", "terms.md", "refunds.md", "cookies.md"):
            path = PROJECT_ROOT / "legal" / fname
            self.assertTrue(path.exists(), f"Missing legal template: {path}")
            content = path.read_text(encoding="utf-8")
            self.assertIn("DRAFT \u2014 REQUIRES LEGAL REVIEW", content)

    def test_mirror_parity_and_no_local_paths_or_emojis(self) -> None:
        """Mirrored skill files and duplicate PRDs must stay synchronized and clean."""
        self.assertEqual(
            (PROJECT_ROOT / "prd.md").read_text(encoding="utf-8"),
            (PROJECT_ROOT / "documents" / "prd.md").read_text(encoding="utf-8"),
        )
        for rel_dir in ("scripts", "references", "assets", "sample_data"):
            for root_file in (PROJECT_ROOT / rel_dir).iterdir():
                if root_file.is_file():
                    mirrored = NESTED_SKILL_DIR / rel_dir / root_file.name
                    self.assertTrue(mirrored.exists(), f"Missing mirrored file: {mirrored}")
                    self.assertEqual(
                        root_file.read_bytes(),
                        mirrored.read_bytes(),
                        f"Mirror mismatch between {root_file} and {mirrored}",
                    )
        self.assertEqual(
            (PROJECT_ROOT / "dashboard.html").read_bytes(),
            (NESTED_SKILL_DIR / "dashboard.html").read_bytes(),
        )

        # Verify zero absolute local paths and zero emoji codepoints in tracked text files
        abs_prefixes = tuple("/" + seg + "/" for seg in ("Users", "home", "usr/local"))
        emoji_re = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")
        for p in PROJECT_ROOT.rglob("*"):
            if ".git" in p.parts or ".pytest_cache" in p.parts or "__pycache__" in p.parts:
                continue
            if not p.is_file() or p.suffix in {".png", ".jpg", ".pyc"}:
                continue
            text = p.read_text(encoding="utf-8")
            for prefix in abs_prefixes:
                self.assertNotIn(prefix, text, f"Absolute path prefix found in {p}")
            self.assertIsNone(emoji_re.search(text), f"Emoji/symbol found in {p}")


if __name__ == "__main__":
    unittest.main()
