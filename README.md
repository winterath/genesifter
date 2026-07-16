# Rare-disease uncertain-variant prioritization

This project builds a reproducible, hypothesis-generating analysis for uncertain ClinVar variants in one gene. The default is **PAH**, a gene associated with phenylketonuria (PKU).

It:

1. Streams the current ClinVar `variant_summary.txt.gz` release and keeps variants whose gene is the selected gene and whose clinical significance includes `Uncertain_significance`.
2. Sends protein HGVS expressions to the free Ensembl VEP REST API for SIFT and PolyPhen predictions.
3. Queries UCSC's public phyloP100way track for a conservation score at each SNV.
4. Queries the public gnomAD GraphQL API for population frequency when possible.
5. Produces a scored CSV, JSON run manifest, and Markdown report.

## Run

```powershell
python -m rare_variant_pipeline --gene PAH --out outputs/pah
```

Useful options:

```powershell
python -m rare_variant_pipeline --gene PAH --assembly GRCh38 --limit 25 --sleep 0.1 --out outputs/pah_smoke
python -m rare_variant_pipeline --gene PAH --offline-clinvar path\to\variant_summary.txt.gz --out outputs/pah_local
```

The full ClinVar summary is large and the annotation services rate-limit requests. The pipeline caches every external response in `out/cache/`, resumes safely, and writes partial outputs if a service is unavailable. `--limit` is intended for smoke tests, not a complete analysis.

## Interpretation

The priority score is a transparent triage heuristic, not a clinical classification. It rewards rarity, deleterious SIFT/PolyPhen calls, and high conservation; it does not replace ACMG/AMP curation, segregation, functional assays, or review of the underlying ClinVar submissions. A rare variant can be benign, and computational predictions are not evidence of disease on their own.

## Data sources

- ClinVar: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
- Ensembl VEP REST: https://rest.ensembl.org/
- UCSC phyloP100way: https://api.genome.ucsc.edu/
- gnomAD GraphQL API: https://gnomad.broadinstitute.org/api
