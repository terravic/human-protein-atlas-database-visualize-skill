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

import functools
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
import urllib.error
import urllib.request

PROJECT_ROOT = Path(__file__).resolve().parent.parent
NESTED_SKILL_DIR = PROJECT_ROOT / "skills" / "human_protein_atlas_database_visualize"
SCRIPTS_DIR = PROJECT_ROOT / "scripts"

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import generate_dashboard as gd  # noqa: E402
import hpa_cli  # noqa: E402
import run_pipeline as rp  # noqa: E402
import visualize_concordance as vc  # noqa: E402
import visualize_subcellular as vs  # noqa: E402
import visualize_tissue_ihc as vt  # noqa: E402


@functools.lru_cache(maxsize=1)
def _render_fresh_tp53_dashboard() -> str:
    """Compile a fresh TP53 dashboard directly from generate_dashboard.py."""
    entry = hpa_cli.get_atlas_entry("ENSG00000141510", mock=True)
    sub = hpa_cli.get_subcellular_location("ENSG00000141510", mock=True)
    ihc = hpa_cli.get_tissue_expression("ENSG00000141510", mock=True)
    payload = gd.build_dashboard_payload("TP53", entry, sub, ihc)
    return gd.render_dashboard_html(payload)


def _run_dashboard_js_harness(
    test_case: unittest.TestCase,
    assertions_js: str,
    *,
    extra_setup_js: str = "",
    query_selector_all_js: str = "() => []",
) -> None:
    """Execute embedded dashboard JS inside a Node vm context with a mock DOM."""
    if shutil.which("node") is None:
        test_case.skipTest("node runtime not installed")

    html_text = _render_fresh_tp53_dashboard()
    data_match = re.search(
        r'<script id="hpa-dashboard-data" type="application/json">\s*(.*?)\s*</script>',
        html_text,
        flags=re.DOTALL,
    )
    cat_match = re.search(
        r'<script id="hpa-profiles-catalog" type="application/json">\s*(.*?)\s*</script>',
        html_text,
        flags=re.DOTALL,
    )
    scripts = re.findall(r"<script(?![^>]*application/json)[^>]*>(.*?)</script>", html_text, flags=re.DOTALL)
    test_case.assertIsNotNone(data_match)
    test_case.assertIsNotNone(cat_match)
    test_case.assertEqual(len(scripts), 1)

    harness = (
        "const vm = require('vm');\n"
        "const assert = require('assert');\n"
        "function makeEl(id) {\n"
        "  const attrs = new Map();\n"
        "  const classes = new Set();\n"
        "  const el = {\n"
        "    id, innerHTML: '', textContent: '', value: '', style: {}, className: '', options: [],\n"
        "    classList: { add: c => classes.add(c), remove: c => classes.delete(c),\n"
        "      toggle: (c, f) => (f === undefined ? (classes.has(c) ? classes.delete(c) : classes.add(c)) : (f ? classes.add(c) : classes.delete(c))),\n"
        "      contains: c => classes.has(c) },\n"
        "    setAttribute: (k, v) => attrs.set(k, String(v)),\n"
        "    getAttribute: k => (attrs.has(k) ? attrs.get(k) : null),\n"
        "    removeAttribute: k => attrs.delete(k),\n"
        "    addEventListener: () => {}, querySelector: () => null, querySelectorAll: () => [], closest: () => null,\n"
        "    appendChild: child => { if (el.options) el.options.push(child); },\n"
        "    click: () => {}, getBoundingClientRect: () => ({ left: 0, top: 0, width: 840, height: 480 })\n"
        "  };\n"
        "  return el;\n"
        "}\n"
        "const els = new Map();\n"
        "const getEl = id => { if (!els.has(id)) els.set(id, makeEl(id)); return els.get(id); };\n"
        f"getEl('hpa-dashboard-data').textContent = {json.dumps(data_match.group(1))};\n"
        f"getEl('hpa-profiles-catalog').textContent = {json.dumps(cat_match.group(1))};\n"
        f"{extra_setup_js}\n"
        "const docEl = makeEl('html'); docEl.setAttribute('data-theme', 'dark');\n"
        "const ctx = {\n"
        "  document: {\n"
        "    documentElement: docEl, getElementById: getEl, createElement: makeEl,\n"
        "    createTextNode: t => ({ textContent: t }),\n"
        "    querySelector: () => null,\n"
        f"    querySelectorAll: {query_selector_all_js},\n"
        "    addEventListener: () => {},\n"
        "  },\n"
        "  window: { location: { origin: 'https://local.test', protocol: 'file:' }, scrollX: 0, scrollY: 0, scrollTo: () => {}, addEventListener: () => {}, matchMedia: () => ({ matches: false, addEventListener: () => {} }) },\n"
        "  performance: { now: () => 1000 }, requestAnimationFrame: () => {}, setTimeout: () => {},\n"
        "  localStorage: { getItem: () => null, setItem: () => {} },\n"
        "  Blob: typeof FakeBlob !== 'undefined' ? FakeBlob : undefined,\n"
        "  URL: Object.assign(URL, { createObjectURL: () => 'blob:mock', revokeObjectURL: () => {} }),\n"
        "  Set, Map, Object, Array, Number, String, Boolean, Math, JSON, Date, RegExp, isFinite, parseFloat, parseInt,\n"
        "};\n"
        "vm.createContext(ctx);\n"
        f"vm.runInContext({json.dumps(scripts[0])}, ctx);\n"
        f"{assertions_js}\n"
    )
    proc = subprocess.run(["node"], input=harness, capture_output=True, text=True, encoding="utf-8", check=False)
    test_case.assertEqual(proc.returncode, 0, f"Node harness tests failed: {proc.stderr}")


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
            "https://www.proteinatlas.org:8443/ENSG00000141510.xml",
            "https://user:pass@www.proteinatlas.org/ENSG00000141510.xml",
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
        """Freshly compiled dashboard HTML must include a restrictive CSP and zero third-party URLs."""
        html_text = _render_fresh_tp53_dashboard()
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
        """Validate generated dashboard JS syntax, security helpers, depth-9 proto guard, bindDashboardPayload, and filtered CSV."""
        extra_setup = (
            "const orgPlasma = makeEl('cell-organelle-plasma-membrane');\n"
            "orgPlasma.setAttribute('data-name', 'Plasma membrane');\n"
            "orgPlasma.setAttribute('data-go', 'GO:0005886');\n"
            "const orgCytosol = makeEl('cell-organelle-cytosol');\n"
            "orgCytosol.setAttribute('data-name', 'Cytosol');\n"
            "orgCytosol.setAttribute('data-go', 'GO:0005829');\n"
            "const orgNodes = [orgPlasma, orgCytosol];\n"
            "let lastBlobParts = null;\n"
            "function FakeBlob(parts) { lastBlobParts = parts; }\n"
        )
        assertions = (
            "assert.strictEqual(ctx.escapeHtml('<img src=x onerror=\"1\">'), '&lt;img src=x onerror=&quot;1&quot;&gt;');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell('=CMD()'), '\"\\'=CMD()\"');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell(' =CMD()'), '\"\\' =CMD()\"');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell('  +1+1'), '\"\\'  +1+1\"');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell('\\t=1'), '\"\\'\\t=1\"');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell('+1+1'), '\"\\'+1+1\"');\n"
            "assert.strictEqual(ctx.sanitizeCsvCell('a\"b'), '\"a\"\"b\"');\n"
            "assert.strictEqual(ctx.sanitizeFilenameSegment('../TP53;rm'), '___TP53_rm');\n"
            "assert.strictEqual(ctx.resolveSameOriginSseUrl('/events'), '/events');\n"
            "assert.strictEqual(ctx.resolveSameOriginSseUrl('https://evil.example/events'), null);\n"
            # Prototype pollution at root and depth > 8
            "const badProto = JSON.parse('{\"gene_symbol\":\"TP53\",\"ensembl_id\":\"ENSG00000141510\",\"tissue_ihc_summary\":{},\"__proto__\":{\"polluted\":true}}');\n"
            "assert.strictEqual(ctx.validateDashboardPayload(badProto), false);\n"
            "const deepProto = JSON.parse('{\"gene_symbol\":\"TP53\",\"ensembl_id\":\"ENSG00000141510\",\"tissue_ihc_summary\":{\"a\":{\"b\":{\"c\":{\"d\":{\"e\":{\"f\":{\"g\":{\"h\":{\"__proto__\":{\"polluted\":true}}}}}}}}}}}');\n"
            "assert.strictEqual(ctx.validateDashboardPayload(deepProto), false);\n"
            # Schema shape parity (bounds, non-object arrays, BOM upload, stale hover/caption reset, aria-pressed)
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'ENSG00000141510',tissue_ihc_summary:{}}), true);\n"
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'ENSG1',tissue_ihc_summary:{}}), false);\n"
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'ENSG00000141510',tissue_ihc_summary:[]}), false);\n"
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'ENSG00000141510',tissue_ihc_summary:{},subcellular_summary:{main_locations:'str'}}), false);\n"
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'ENSG00000141510',tissue_ihc_summary:{organ_systems:{Digestive:[null]}}}), false);\n"
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'ENSG00000141510',tissue_ihc_summary:{},concordance_summary:{concordance_score:1.5}}), false);\n"
            "assert.strictEqual(ctx.validateDashboardPayload({gene_symbol:'TP53',ensembl_id:'ENSG00000141510',tissue_ihc_summary:{},concordance_summary:{tissue_points:[null]}}), false);\n"
            # Multi-tab DOM binding on profile switch (TP53 -> ERBB2), including stale hover/caption reset & aria-pressed
            "vm.runInContext(`nodeMapState.hoverSystem = 'Digestive'; scatterState.hoverIdx = 2; physicsState.mode = 'NETWORK';`, ctx);\n"
            "ctx.switchGeneProfile('ERBB2');\n"
            "assert.strictEqual(getEl('profile-selector').value, 'ERBB2');\n"
            "assert.strictEqual(vm.runInContext('nodeMapState.hoverSystem', ctx), null);\n"
            "assert.strictEqual(vm.runInContext('scatterState.hoverIdx', ctx), -1);\n"
            "assert.ok(getEl('nodemap-summary-desc').textContent.includes('ERBB2'), 'Node map description must update to ERBB2');\n"
            "assert.ok(getEl('viewport-3d-mode-caption').textContent.includes('10 Organ Hubs'), '3D network caption must update');\n"
            "ctx.filterAnatomicalCards('HIGH');\n"
            "assert.strictEqual(getEl('btn-anat-high').getAttribute('aria-pressed'), 'true');\n"
            "assert.strictEqual(getEl('btn-anat-all').getAttribute('aria-pressed'), 'false');\n"
            "ctx.filterAnatomicalCards('ALL');\n"
            "assert.ok(getEl('pathology-table-body').innerHTML.includes('Cervical cancer'), 'Pathology table must update to ERBB2');\n"
            "assert.ok(getEl('pathology-summary-desc').textContent.includes('Gene amplification'), 'Pathology desc must update to ERBB2');\n"
            "assert.ok(getEl('go-annotation-tbody').innerHTML.includes('Plasma membrane'), 'GO table must update to ERBB2');\n"
            "assert.ok(getEl('phys-insp-subtitle').textContent.includes('ERBB2'), '3D inspector must update to ERBB2');\n"
            "assert.strictEqual(getEl('insp-name').textContent, 'Plasma membrane, Cell junctions');\n"
            "assert.strictEqual(orgPlasma.getAttribute('aria-label'), 'Plasma membrane (GO:0005886) [MAIN]');\n"
            "assert.strictEqual(orgPlasma.getAttribute('stroke-dasharray'), null);\n"
            "assert.strictEqual(orgCytosol.getAttribute('aria-label'), 'Cytosol (GO:0005829) [ADDITIONAL]');\n"
            "assert.strictEqual(orgCytosol.getAttribute('stroke-dasharray'), '6,3.5');\n"
            # BOM JSON upload and missing-RNA non-fabrication in 3D network scene
            "ctx.FileReader = class { readAsText(f) { this.onload({ target: { result: '\\uFEFF' + f._text } }); } };\n"
            "const customPayload = { gene_symbol: 'BRCA1', ensembl_id: 'ENSG00000012048', tissue_ihc_summary: { total_tissues_profiled: 1, organ_systems: { Digestive: [{ tissue: 'liver', level: 'High', score: 3 }] } }, concordance_summary: { concordance_score: 0.0, tissue_points: [] } };\n"
            "const fakeInput = { files: [{ size: 128, _text: JSON.stringify(customPayload) }], value: 'brca1.json' };\n"
            "ctx.handleCustomJsonUpload({ target: fakeInput });\n"
            "assert.strictEqual(fakeInput.value, '', 'Upload input must reset so same file can be re-uploaded');\n"
            "assert.strictEqual(getEl('hdr-gene-symbol').textContent, 'BRCA1');\n"
            "const liverNode = vm.runInContext(`physicsState.nodes.find(n => n.name === 'liver')`, ctx);\n"
            "assert.ok(liverNode && liverNode.metricSub.includes('N/A') && !liverNode.metricSub.includes('10.0 nTPM'), 'Missing RNA must not fabricate 10.0 nTPM');\n"
            # Switch back to ERBB2 for CSV export check
            "ctx.switchGeneProfile('ERBB2');\n"
            # Filtered CSV export respects #explorer-search
            "getEl('explorer-search').value = 'liver';\n"
            "ctx.exportTissueCsv();\n"
            "const csvLines = lastBlobParts[0].split('\\n');\n"
            "assert.strictEqual(csvLines.length, 2, 'Filtered CSV must contain header + 1 liver row, got ' + csvLines.length);\n"
            "assert.ok(csvLines[1].toLowerCase().includes('liver'));\n"
        )
        _run_dashboard_js_harness(
            self,
            assertions,
            extra_setup_js=extra_setup,
            query_selector_all_js="sel => (sel === '.organelle-node' ? orgNodes : [])",
        )

    def test_stored_xss_sinks_and_nan_json_rejected(self) -> None:
        """Pre-enriched counts, system_color, quadrant_counts, and NaN JSON must neutralize/reject attacks."""
        entry = hpa_cli.get_atlas_entry("ENSG00000141510", mock=True)
        sub = hpa_cli.get_subcellular_location("ENSG00000141510", mock=True)
        ihc = vt.analyze_tissue_ihc(hpa_cli.get_tissue_expression("ENSG00000141510", mock=True))
        ihc["total_tissues_profiled"] = '<img src=x onerror="alert(3)">'
        payload = gd.build_dashboard_payload("TP53", entry, sub, ihc)
        with self.assertRaises(ValueError):
            gd.render_dashboard_html(payload)

        bad_color_ihc = vt.analyze_tissue_ihc(hpa_cli.get_tissue_expression("ENSG00000141510", mock=True))
        bad_color_ihc["ranked_organ_systems"][0]["system_color"] = 'red"><img src=x onerror=alert(1)>'
        ihc_html = vt.render_tissue_ihc_html(bad_color_ihc)
        self.assertNotIn("onerror=", ihc_html)
        self.assertIn("background-color:#787774", ihc_html)

        bad_conc = {
            "concordance_score": 0.5,
            "concordance_classification": "Moderate",
            "reliability": "Approved",
            "quadrant_counts": {"Concordant High": "<img src=x onerror=alert(1)>"},
        }
        with self.assertRaises(ValueError):
            vc.render_concordance_html(bad_conc)

        with self.assertRaises(ValueError):
            gd._safe_json_for_script_tag({"bad": float("nan")})

    def test_http_redirect_ssrf_downgrade_and_retry_boundaries(self) -> None:
        """Redirect handler must block off-host/HTTP redirects; client must validate bounds and skip 4xx retries."""
        handler = hpa_cli._ValidatedRedirectHandler()
        orig_req = urllib.request.Request("https://www.proteinatlas.org/ENSG00000141510.xml")
        with self.assertRaises(ValueError):
            handler.redirect_request(orig_req, None, 302, "Found", {}, "https://evil.example/steal")
        with self.assertRaises(ValueError):
            handler.redirect_request(orig_req, None, 301, "Moved", {}, "http://www.proteinatlas.org/ENSG00000141510.xml")
        allowed_req = handler.redirect_request(orig_req, None, 302, "Found", {}, "/ENSG00000141510.xml")
        self.assertEqual(allowed_req.full_url, "https://www.proteinatlas.org/ENSG00000141510.xml")

        for bad_qps in (float("nan"), float("inf"), 0, -1.0, True):
            with self.assertRaises(ValueError):
                hpa_cli.RateLimitedHttpClient(qps=bad_qps)

        with mock.patch.dict(os.environ, {"HTTPS_PROXY": "http://127.0.0.1:9", "https_proxy": "http://127.0.0.1:9"}):
            client = hpa_cli.RateLimitedHttpClient(qps=10.0)
            handler_types = {type(h) for h in client._opener.handlers}
            self.assertNotIn(urllib.request.ProxyHandler, handler_types)
            self.assertNotIn(urllib.request.HTTPHandler, handler_types)

        # UTF-8 BOM response decoding and HTTPError.close() cleanup
        bom_resp = mock.MagicMock()
        bom_resp.__enter__.return_value.read.return_value = b'\xef\xbb\xbf{"ok": true}'
        with mock.patch.object(client, "_throttle"), \
             mock.patch.object(client._opener, "open", return_value=bom_resp):
            self.assertEqual(client.get_text("https://www.proteinatlas.org/ENSG00000141510.xml"), '{"ok": true}')

        with self.assertRaises(ValueError):
            client.get_text("https://www.proteinatlas.org/ENSG00000141510.xml", retries=0)
        with self.assertRaises(ValueError):
            client.get_text("https://www.proteinatlas.org/ENSG00000141510.xml", timeout=float("nan"))

        err_404 = urllib.error.HTTPError(
            "https://www.proteinatlas.org/ENSG00000141510.xml", 404, "Not Found", {}, None
        )
        with mock.patch.object(err_404, "close") as mock_close_404, \
             mock.patch.object(client, "_throttle"), \
             mock.patch.object(client._opener, "open", side_effect=err_404) as mock_open, \
             mock.patch("hpa_cli.time.sleep") as mock_sleep:
            with self.assertRaises(RuntimeError):
                client.get_text("https://www.proteinatlas.org/ENSG00000141510.xml", retries=3)
            self.assertEqual(mock_open.call_count, 1)
            mock_close_404.assert_called_once()
            mock_sleep.assert_not_called()

        err_500 = urllib.error.HTTPError(
            "https://www.proteinatlas.org/ENSG00000141510.xml", 500, "Server Error", {}, None
        )
        with mock.patch.object(client, "_throttle"), \
             mock.patch.object(client._opener, "open", side_effect=err_500) as mock_open, \
             mock.patch("hpa_cli.time.sleep") as mock_sleep:
            with self.assertRaises(RuntimeError):
                client.get_text("https://www.proteinatlas.org/ENSG00000141510.xml", retries=3)
            self.assertEqual(mock_open.call_count, 3)
            self.assertEqual(mock_sleep.call_args_list, [mock.call(0.5), mock.call(1.0)])

    def test_license_guard_stderr_only_and_readonly_fallback(self) -> None:
        """License notice must print only to stderr and never crash on read-only workspaces (Linux, root CI, Windows)."""
        with tempfile.TemporaryDirectory() as tmpdir:
            ro_root = Path(tmpdir) / "ro_ws"
            ro_root.mkdir()
            out_buf = io.StringIO()
            err_buf = io.StringIO()
            with mock.patch("hpa_cli.resolve_workspace_root", return_value=ro_root), \
                 mock.patch("sys.stdout", out_buf), \
                 mock.patch("sys.stderr", err_buf), \
                 mock.patch("hpa_cli.Path.cwd", return_value=ro_root), \
                 mock.patch.object(Path, "mkdir", side_effect=PermissionError("read-only filesystem")):
                hpa_cli.verify_license_guard()
            self.assertEqual(out_buf.getvalue(), "", "License notice must not write to stdout")
            self.assertIn("NOTICE:", err_buf.getvalue())

            # Explicit --update-root-dashboard must fail closed when target write fails
            with mock.patch("run_pipeline._atomic_write_text", side_effect=PermissionError("read-only")):
                with self.assertRaises(PermissionError):
                    rp._sync_root_dashboards(ro_root, Path(tmpdir) / "out" / "dashboard.html", "<html></html>")


class TestAccessibilityAndHygiene(unittest.TestCase):
    """Verify WCAG 2.2 AA contrast, landmarks, ARIA semantics, legal drafts, and mirror parity."""

    def test_wcag_landmarks_aria_tabs_focus_and_reduced_motion(self) -> None:
        """Freshly rendered dashboard HTML must satisfy WCAG 2.2 AA semantic structure and keyboard requirements."""
        html_text = _render_fresh_tp53_dashboard()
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
        """All Light and Dark mode text and UI control CSS token pairs must satisfy WCAG 2.2 AA."""
        html_text = _render_fresh_tp53_dashboard()
        light_block = re.search(r':root,\s*html\[data-theme="light"\]\s*\{([^}]*)\}', html_text)
        dark_block = re.search(r'html\[data-theme="dark"\]\s*\{([^}]*)\}', html_text)
        self.assertIsNotNone(light_block, "Missing light theme CSS token block")
        self.assertIsNotNone(dark_block, "Missing dark theme CSS token block")

        def parse_hex_vars(block: str) -> dict[str, str]:
            return dict(re.findall(r"(--[a-z0-9-]+)\s*:\s*(#[0-9a-fA-F]{6})\b", block))

        light = parse_hex_vars(light_block.group(1))
        dark = parse_hex_vars(dark_block.group(1))

        text_pairs = [
            (light["--text-primary"], light["--bg-surface"]),
            (light["--text-primary"], light["--bg-page"]),
            (light["--text-secondary"], light["--bg-surface"]),
            (light["--text-secondary"], light["--bg-page"]),
            (light["--text-teal"], light["--bg-surface"]),
            ("#FFFFFF", light["--btn-primary-bg"]),
            (light["--text-emerald"], light["--bg-surface"]),
            (light["--text-amber"], light["--bg-surface"]),
            (light["--text-indigo"], light["--bg-surface"]),
            (light["--text-rose"], light["--bg-surface"]),
            ("#FFFFFF", light["--badge-med-bg"]),
            ("#FFFFFF", light["--badge-high-bg"]),
            (dark["--text-primary"], dark["--bg-surface"]),
            (dark["--text-primary"], dark["--bg-page"]),
            (dark["--text-secondary"], dark["--bg-surface"]),
            (dark["--text-teal"], dark["--bg-surface"]),
            (dark["--text-emerald"], dark["--bg-surface"]),
            (dark["--text-amber"], dark["--bg-surface"]),
            (dark["--text-indigo"], dark["--bg-surface"]),
            (dark["--text-rose"], dark["--bg-surface"]),
        ]
        for fg, bg in text_pairs:
            ratio = _contrast_ratio(fg, bg)
            self.assertGreaterEqual(ratio, 4.5, f"Text contrast {fg} on {bg} is {ratio:.2f}:1 (< 4.5:1)")

        ui_pairs = [
            (light["--control-border"], light["--bg-surface"]),
            (light["--control-border"], light["--bg-page"]),
            (dark["--control-border"], dark["--bg-surface"]),
            (dark["--control-border"], dark["--bg-page"]),
            (light["--focus-ring"], light["--bg-surface"]),
            (dark["--focus-ring"], dark["--bg-surface"]),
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
            (PROJECT_ROOT / "SKILL.md").read_bytes(),
            (NESTED_SKILL_DIR / "SKILL.md").read_bytes(),
        )
        self.assertEqual(
            (PROJECT_ROOT / "dashboard.html").read_bytes(),
            (NESTED_SKILL_DIR / "dashboard.html").read_bytes(),
        )

        # Verify zero absolute local paths and zero emoji codepoints in tracked text files
        abs_prefixes = tuple("/" + seg + "/" for seg in ("Users", "home", "usr/local"))
        emoji_re = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")
        excluded_dirs = {".git", ".pytest_cache", "__pycache__", ".venv", "venv", "output"}
        for p in PROJECT_ROOT.rglob("*"):
            if excluded_dirs.intersection(p.parts):
                continue
            if not p.is_file() or p.suffix in {".png", ".jpg", ".pyc"}:
                continue
            text = p.read_text(encoding="utf-8")
            for prefix in abs_prefixes:
                self.assertNotIn(prefix, text, f"Absolute path prefix found in {p}")
            self.assertIsNone(emoji_re.search(text), f"Emoji/symbol found in {p}")


class TestVisualizationCraftAndAdaptiveLod(unittest.TestCase):
    """Verify volumetric SVG anatomy, non-crossing callouts, adaptive LOD, and zero-overlap spacing."""

    @staticmethod
    def _segments_intersect(
        p1: tuple[float, float],
        p2: tuple[float, float],
        p3: tuple[float, float],
        p4: tuple[float, float],
    ) -> bool:
        def ccw(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> float:
            return (c[1] - a[1]) * (b[0] - a[0]) - (b[1] - a[1]) * (c[0] - a[0])

        d1 = ccw(p3, p4, p1)
        d2 = ccw(p3, p4, p2)
        d3 = ccw(p1, p2, p3)
        d4 = ccw(p1, p2, p4)
        return ((d1 > 0 and d2 < 0) or (d1 < 0 and d2 > 0)) and (
            (d3 > 0 and d4 < 0) or (d3 < 0 and d4 > 0)
        )

    def test_subcellular_svg_volumetric_anatomy_and_non_crossing_callouts(self) -> None:
        """2D subcellular schematic must emit volumetric defs, anatomical details, and non-crossing callouts."""
        raw = hpa_cli.get_subcellular_location("ENSG00000141510", mock=True)
        enriched = vs.enrich_subcellular_data(raw)
        svg_html = vs.render_subcellular_svg(enriched)

        for required in [
            'id="hpa-subcellular-schematic-svg"',
            'viewBox="0 0 960 600"',
            'id="subcell-main-grad"',
            'id="subcell-add-grad"',
            'id="subcell-inactive-grad"',
            'id="subcell-active-glow"',
            'id="subcell-pan-zoom-group"',
            'id="subcell-callouts-layer"',
            'class="subcell-go-sublabel"',
            "Nucleoplasm [MAIN]",
        ]:
            self.assertIn(required, svg_html, f"Missing subcellular SVG feature: {required}")

        callouts = re.findall(r'data-callout-for="([^"]+)"', svg_html)
        self.assertEqual(len(callouts), 15, f"Expected 15 subcellular callouts, got {len(callouts)}")

        # Parse all 15 leader polylines and assert zero pairwise segment intersections
        polylines = re.findall(
            r'data-callout-for="[^"]+"><polyline points="([^"]+)"',
            svg_html,
        )
        self.assertEqual(len(polylines), 15)
        segments_by_callout: list[list[tuple[tuple[float, float], tuple[float, float]]]] = []
        for pts_str in polylines:
            pts = [tuple(float(v) for v in pair.split(",")) for pair in pts_str.strip().split()]
            segs = [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
            segments_by_callout.append(segs)

        crossings = 0
        for i in range(len(segments_by_callout)):
            for j in range(i + 1, len(segments_by_callout)):
                for s1 in segments_by_callout[i]:
                    for s2 in segments_by_callout[j]:
                        if self._segments_intersect(s1[0], s1[1], s2[0], s2[1]):
                            crossings += 1
        self.assertEqual(crossings, 0, f"Found {crossings} crossing subcellular callout leader lines")

    def test_dashboard_lod_controls_and_expanded_viewboxes(self) -> None:
        """Freshly compiled dashboard must expose LOD controls and spacious viewBoxes for all 4 visualizations."""
        html_text = _render_fresh_tp53_dashboard()
        for svg_id, vbox in [
            ("hpa-3d-physics-viewport", "0 0 840 480"),
            ("hpa-relationship-node-map", "0 0 1240 680"),
            ("concordance-scatter-viewport", "0 0 920 380"),
            ("hpa-subcellular-schematic-svg", "0 0 960 600"),
        ]:
            self.assertRegex(
                html_text,
                rf'<svg[^>]*id="{re.escape(svg_id)}"[^>]*viewBox="{re.escape(vbox)}"',
                f"Missing expanded viewBox {vbox} on #{svg_id}",
            )
        for snippet in [
            'id="lod-select-3d"',
            'id="lod-select-nodemap"',
            'id="lod-select-scatter"',
            'id="viewport-3d-lod-readout"',
            'id="nodemap-lod-readout"',
            'id="subcell-lod-readout"',
        ]:
            self.assertIn(snippet, html_text, f"Missing dashboard visualization control: {snippet}")

    def test_lod_tiers_collision_avoidance_and_rendered_layout_via_node(self) -> None:
        """Verify adaptive LOD tiers, obstacle-aware label collision avoidance, and zero-overlap rendering."""
        assertions = (
            # 1. Verify LOD tiers and overrides
            "assert.strictEqual(ctx.computeLodTier(0.70, 'AUTO'), 'OVERVIEW');\n"
            "assert.strictEqual(ctx.computeLodTier(1.00, 'AUTO'), 'STANDARD');\n"
            "assert.strictEqual(ctx.computeLodTier(1.40, 'AUTO'), 'DETAILED');\n"
            "assert.strictEqual(ctx.computeLodTier(2.00, 'MINIMAL'), 'OVERVIEW');\n"
            "assert.strictEqual(ctx.computeLodTier(0.60, 'ALL'), 'DETAILED');\n"
            # 2. Verify placeNonOverlappingLabels zero-overlap and obstacle avoidance
            "const crowded = [];\n"
            "for (let i = 0; i < 12; i++) {\n"
            "  crowded.push({ x: 200, y: 150, text: 'Organelle_' + i, priority: 400 - i * 10 });\n"
            "}\n"
            "crowded.push({ x: 200, y: 150, text: 'Hovered', priority: 1000, force: true });\n"
            "const obs = [{ x: 185, y: 135, w: 30, h: 30 }];\n"
            "const placed = ctx.placeNonOverlappingLabels(crowded, { x0: 0, y0: 0, x1: 600, y1: 400 }, 4, obs);\n"
            "assert.ok(placed.some(p => p.text === 'Hovered'), 'Forced hover label must be placed');\n"
            "for (let i = 0; i < placed.length; i++) {\n"
            "  for (let j = i + 1; j < placed.length; j++) {\n"
            "    const a = placed[i], b = placed[j];\n"
            "    const hit = !(a.x + a.w <= b.x || b.x + b.w <= a.x || a.y + a.h <= b.y || b.y + b.h <= a.y);\n"
            "    assert.strictEqual(hit, false, 'Placed pills must never overlap');\n"
            "  }\n"
            "}\n"
            # 3. Verify computeProportionalSectors covers 10 organ systems without overlap
            "const sysMap = vm.runInContext('dashboardData.tissue_ihc_summary.organ_systems', ctx);\n"
            "const sectors = ctx.computeProportionalSectors(sysMap);\n"
            "assert.strictEqual(sectors.length, 10);\n"
            "for (let i = 0; i < sectors.length; i++) {\n"
            "  assert.ok(sectors[i].endAngle > sectors[i].startAngle);\n"
            "  if (i > 0) assert.ok(sectors[i].startAngle > sectors[i - 1].endAngle, 'Sectors must have positive gap');\n"
            "}\n"
            "const dig = sectors.find(s => s.name === 'Digestive');\n"
            "const cv = sectors.find(s => s.name === 'Cardiovascular');\n"
            "assert.ok(dig.span > cv.span, '11-tissue Digestive sector must receive wider arc than 1-tissue Cardiovascular');\n"
            # 4. Verify live SVG renders across viewports & zoom levels have zero pill overlaps
            "function countPillOverlaps(svgStr) {\n"
            "  const ms = [...svgStr.matchAll(/<rect x=\"([-\\d.]+)\" y=\"([-\\d.]+)\" width=\"([\\d.]+)\" height=\"([\\d.]+)\" rx=\"4\\.5\"/g)];\n"
            "  const boxes = ms.map(m => ({ x: parseFloat(m[1]), y: parseFloat(m[2]), w: parseFloat(m[3]), h: parseFloat(m[4]) }));\n"
            "  let ov = 0;\n"
            "  for (let i = 0; i < boxes.length; i++) {\n"
            "    for (let j = i + 1; j < boxes.length; j++) {\n"
            "      const a = boxes[i], b = boxes[j];\n"
            "      if (!(a.x + a.w <= b.x || b.x + b.w <= a.x || a.y + a.h <= b.y || b.y + b.h <= a.y)) ov++;\n"
            "    }\n"
            "  }\n"
            "  return { count: boxes.length, overlaps: ov };\n"
            "}\n"
            "vm.runInContext(`physicsState.paused = true; physicsState.mode = 'CELL'; physicsState.zoom = 1.0; rebuild3DPhysicsScene(); physicsState.dirty = true; stepAndRender3DViewport();`, ctx);\n"
            "const s3d = countPillOverlaps(getEl('hpa-3d-physics-viewport').innerHTML);\n"
            "assert.ok(s3d.count >= 5 && s3d.overlaps === 0, '3D Cell pills overlap: ' + JSON.stringify(s3d));\n"
            "vm.runInContext(`nodeMapState.zoom = 0.72; renderRelationshipNodeMap();`, ctx);\n"
            "const nmOv = countPillOverlaps(getEl('hpa-relationship-node-map').innerHTML);\n"
            "assert.strictEqual(nmOv.count, 10, 'Overview node map should place all 10 organ hub pills');\n"
            "assert.strictEqual(nmOv.overlaps, 0, 'Overview node map pills must not overlap');\n"
            "vm.runInContext(`nodeMapState.zoom = 1.0; renderRelationshipNodeMap();`, ctx);\n"
            "const nmStd = countPillOverlaps(getEl('hpa-relationship-node-map').innerHTML);\n"
            "assert.ok(nmStd.count >= 20 && nmStd.overlaps === 0, 'Standard node map pills overlap: ' + JSON.stringify(nmStd));\n"
            "vm.runInContext(`scatterState.zoom = 1.45; draw2DConcordanceScatter();`, ctx);\n"
            "const scDet = countPillOverlaps(getEl('concordance-scatter-viewport').innerHTML);\n"
            "assert.ok(scDet.count >= 6 && scDet.overlaps === 0, 'Detailed scatter pills overlap: ' + JSON.stringify(scDet));\n"
        )
        _run_dashboard_js_harness(self, assertions)


if __name__ == "__main__":
    unittest.main()
