# HPA Dashboard JSON Data Island Schema

The standalone interactive HTML5 dashboard (`dashboard.html`) embeds a structured JSON payload inside `<script id="hpa-dashboard-data" type="application/json">`. This schema allows the dashboard to render offline when opened directly from `./dashboard.html` or over HTTP with Server-Sent Events (SSE) without requiring live upstream API requests.

```json
{
  "gene_symbol": "TP53",
  "ensembl_id": "ENSG00000141510",
  "uniprot_id": "P04637",
  "gene_description": "tumor protein p53",
  "gene_synonyms": ["p53", "LFS1"],
  "validation_status": "Approved",
  "system_theme": "dark",
  "rna_protein_agreement": {
    "reliability": "Approved",
    "description": "Consistency between RNA-seq and antibody staining"
  },
  "pipeline_provenance": {
    "input_gene_symbol": "TP53",
    "input_ensembl_id": "ENSG00000141510",
    "tissues_evaluated": 44,
    "organ_systems_mapped": 10,
    "subcellular_compartments_mapped": 2,
    "rate_limit_policy": "2.0 QPS (CC BY-SA 4.0 Verified)",
    "host_system_theme": "dark"
  },
  "subcellular_summary": {
    "main_locations": ["Nucleoplasm"],
    "additional_locations": ["Cytosol"],
    "locations_all": ["Nucleoplasm", "Cytosol"],
    "active_organelle_ids": ["cell-organelle-nucleoplasm", "cell-organelle-cytosol"]
  },
  "tissue_ihc_summary": {
    "total_tissues_profiled": 44,
    "high_expression_count": 12,
    "medium_expression_count": 18,
    "low_expression_count": 8,
    "not_detected_count": 6,
    "organ_systems": {
      "Central Nervous System": [
        {"tissue": "cerebral cortex", "organ": "brain", "level": "Medium", "score": 2},
        {"tissue": "cerebellum", "organ": "brain", "level": "High", "score": 3}
      ]
    }
  },
  "concordance_summary": {
    "concordance_score": 0.82,
    "concordance_classification": "High Concordance",
    "discordant_tissues": []
  },
  "pathology_summary": {
    "prognostic_status": "Unfavorable",
    "cancer_types_summary": "High expression associated with poor prognosis in head and neck cancer"
  }
}
```

## Security and Validation Rules

- **Script-Tag Safe Serialization**: Before embedding payloads inside `<script id="hpa-dashboard-data" type="application/json">`, `<`, `>`, `&`, `\u2028`, and `\u2029` are Unicode-escaped to prevent premature script tag termination.
- **Inbound Payload Validation**: Both client-side custom JSON uploads (capped at 10 MB) and same-origin Server-Sent Events (SSE) messages are validated against required fields (`gene_symbol`, canonical `ensembl_id`, and `tissue_ihc_summary`) and rejected if forbidden prototype keys (`__proto__`, `constructor`, `prototype`) are present.
