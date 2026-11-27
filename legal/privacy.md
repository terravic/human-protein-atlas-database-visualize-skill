# Privacy Policy Template

> **DRAFT — REQUIRES LEGAL REVIEW**
> This document is a template prepared for review by qualified legal counsel. Replace all bracketed placeholder tokens before publication.

- **Entity / Maintainer**: Project Contributors
- **Contact Email**: `[CONTACT_EMAIL]`
- **Mailing Address**: `[REGISTERED_ADDRESS]`
- **Effective Date**: `[EFFECTIVE_DATE]`

---

## 1. Scope

This policy describes how the `human-protein-atlas-database-visualize` software package and its generated standalone HTML5 dashboard (`dashboard.html`) handle data when executed locally or hosted by Project Contributors.

## 2. Data Collection and Minimization

- **No Personal Data Storage**: This software operates as a stateless local Python command-line utility and static HTML5 report generator. It does not maintain user accounts, databases, or server-side session storage, and does not collect, process, or store Personally Identifiable Information (PII) or Protected Health Information (PHI).
- **Local Browser Preferences**: When viewing `dashboard.html`, the browser stores only non-personal interface appearance keys (`theme_mode` and `hpa_ui_theme`) in local browser storage (`localStorage`) with values restricted to `light`, `dark`, or `system`.
- **Offline Execution (`--mock`)**: Executing the CLI with `--mock` reads local sample fixture files and makes zero outbound network requests.

## 3. External Data Sources and Third-Party Processors

When executed in live mode (without `--mock`), the local Python CLI issues HTTPS requests solely to:

| Service Provider | Endpoint | Region / Jurisdiction | Data Sent | License / Terms |
|---|---|---|---|---|
| Human Protein Atlas (HPA) Consortium | `https://www.proteinatlas.org/` | Sweden (European Economic Area) | Public gene symbols, Ensembl gene IDs, HPA query strings, and standard HTTP client metadata (including requester IP address) | CC BY-SA 4.0 (`https://www.proteinatlas.org/about/licence`) |

The generated `dashboard.html` enforces a strict Content-Security-Policy blocking external web fonts, third-party CDNs, tracking scripts, and cross-origin network requests.

## 4. Data Retention, Erasure, and Portability

- Because Project Contributors do not store user accounts or personal data through this software, no centralized user data retention schedule applies to local executions.
- If Project Contributors deploy `dashboard.html` on hosted infrastructure that maintains HTTP access logs (which may contain client IP addresses under GDPR), insert hosting log retention duration (`[LOG_RETENTION_DAYS]`) and erasure/export request procedures (`[DATA_SUBJECT_REQUEST_EMAIL]`, response SLA within 30 days under GDPR).
- Users can export loaded scientific tables directly from `dashboard.html` in JSON and CSV formats and clear local browser preferences through browser storage settings.

## 5. Contact

Questions regarding data protection may be directed to `[CONTACT_EMAIL]` or `[DATA_PROTECTION_OFFICER_CONTACT]`.
