# Subcellular Localization Discordance Screen

A proteome-wide, three-way subcellular localization comparison across three orthogonal modalities:

- **OpenCell**: live-cell endogenous split-mNG2 tagging in HEK293T
- **Human Protein Atlas (HPA)**: fixed-cell immunofluorescence across human cell lines
- **grassp**: native mass spectrometry subcellular proteomics (pan-human integrated map plus standalone `Hein_2025_HEK293_WT` OrgIP and `Frank_2026_HEK293` DC HEK293T maps)

Using 2-against-1 voting across 1,087 harmonized human proteins and a standalone HEK293T mass spectrometry cross-check (1,066 proteins), this pipeline separates cell-line biology from modality-specific technical artifacts: terminal tagging scars in OpenCell, fixation washout and antibody reliability issues in HPA, and peripheral membrane dissociation during cell lysis in grassp.

## Key Results

- **3-way agreement:** 847 / 1,087 proteins (77.9%)
- **2-pair multi-localization bridges:** 118 proteins
- **Strict 2v1 outliers:** 62 HPA-only, 27 grassp-only, 24 OpenCell-only (20 validated as tagging artifacts against HEK293T MS; 4 reflecting HEK293T-specific biology)
- **All 3 disagree:** 9 proteins
- **Interactive explorer:** `results/subcellular_discordance_report.html`
- **Full statistical summary:** `results/summary_report.md`

## Repository Layout

- `scripts/01a_extract_tabular.py`, `01b_extract_h5ad.py`: extract compact Parquet/CSV tables from OpenCell, HPA, UniProt, and grassp `.h5ad` maps
- `scripts/02_harmonize.py`: canonical UniProt/HGNC mapping and 13-compartment ontology projection
- `scripts/03_triangulate.py`, `03b_fetch_hpa_hek293.py`: 2v1 classification and HEK293T confounding control
- `scripts/04_stats_and_rankings.py`: Fisher's exact and Mann-Whitney U enrichment tests with Benjamini-Hochberg FDR correction
- `scripts/06a_fetch_all_outlier_assets.py`, `06b_build_venn_app.py`: interactive dark-theme Venn and protein explorer HTML generator
- `data/processed/`: harmonized Parquet/CSV tables and thumbnail caches
- `results/`: triangulation tables, hypothesis test results, and interactive HTML report

## Reproducing the Environment

```bash
uv sync
```
