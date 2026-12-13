# B-Cell and Adaptive Immune Activation in Long-Term Peritoneal Dialysis Effluent

**Reproducibility repository** for the transcriptomic re-analysis with single-cell
localization of the peritoneal B-cell/adaptive-immune signal in long-term peritoneal
dialysis (PD).

This repository contains all analysis scripts, result tables and figures supporting the
manuscript. The two analysed datasets are **publicly available** on NCBI GEO and are not
re-uploaded here (see [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md)).

## Datasets

| Dataset | Description | Accession |
|---|---|---|
| GSE125498 | Peritoneal effluent cells, long-term PD (n=13) vs short-term PD (n=20) | GEO: GSE125498 |
| GSE130888 | Human peritoneal single-cell RNA-seq, normal / short-term / long-term PD (13 samples) | GEO: GSE130888 |

## Repository structure

```
.
├── README.md
├── DATA_AVAILABILITY.md      # raw-data sources & retrieval instructions
├── code/                     # R analysis scripts (run in numbered order)
├── results/                  # all result tables (TSV)
└── figures/                  # the four manuscript figures (PNG)
```

### `code/`

Numbered R scripts reproducing the analysis, from data preprocessing through the
single-cell attribution and the pseudobulk independent validation:

- `00_protocol.md` — pre-specified analysis protocol
- `01_preprocess.R` — GSE125498 preprocessing & quantile normalization
- `02_dea.R` — differential expression (dual-threshold DEG)
- `06_enrich_ppi.R` — STRING PPI network & hub-gene ranking
- `06b_go.R` — GO / KEGG enrichment
- `09_figures.R` — legacy figure generation (superseded by `17`/`21`)
- `15_gse130888_analyze.R` — GSE130888 single-cell load, QC, clustering, annotation
- `16_clinical_association.R` — B-cell ssGSEA scoring & dialysis-age association
- `17_figures_revised.R` — revised figures (fig3, fig4)
- `18_fig1b_revised.R` — revised labeled volcano plot (fig1b)
- `19_sc_trend_tests.R` — Jonckheere–Terpstra trend tests on single-cell abundance
- `20_b_plasma_cd24.R` — B/plasma-cell sub-cluster identification & CD24 statistics
- `21_figures_current.R` — current-QC single-cell results & figures
- `22_pseudobulk_validation.R` — independent pseudobulk validation of the B-cell signature
- `23_sc_standard_qc.R` — standard single-cell QC: doublet removal (scDblFinder), ambient-RNA correction (SoupX), Harmony batch integration, resolution sensitivity, marker dot plot

### `results/`

All result tables: differential expression, enrichment, PPI, single-cell cluster scores,
per-sample B-cell fractions, trend tests, CD24 statistics, B-cell ssGSEA scores, the
integrated clinical-association table, the pseudobulk validation tables, and the
standard-QC supplementary tables (doublet summary, SoupX contamination, resolution
sensitivity, B-cell robustness).

### `figures/`

- `fig1b_volcano_labeled.png` — volcano plot (submitted as Figure 1)
- `fig2_ppi_network.png` — PPI network (Figure 2)
- `fig3_scrna_gse130888.png` — single-cell attribution (Figure 3)
- `fig4_bcell_gradient.png` — B-cell signal along the dialysis-age gradient (Figure 4)

Supplementary figures from the standard single-cell QC pipeline (script `23`):

- `supp_sc_doublet_rate.png` — doublet rate per sample (scDblFinder)
- `supp_sc_harmony_umap.png` — Harmony UMAP by sample group and by cluster
- `supp_sc_resolution_sensitivity.png` — B-cell fraction across clustering resolutions
- `supp_sc_marker_dotplot.png` — marker dot plot across cell types

## Reproducing the analysis

1. **Download the raw data** from GEO (see `DATA_AVAILABILITY.md`) and place it under a
   `data/raw/` directory.
2. Each script sets a `root` variable pointing to the project directory (e.g.
   `root <- ".../tbi_peritoneum_bioinfo"`). **Adjust this path** to your local location
   before running.
3. Run the scripts in numeric order. Required R packages: `Seurat`, `Matrix`,
   `data.table`, `magrittr`, `GSVA`, `limma`, `clusterProfiler`, `igraph`, `httr`,
   `jsonlite`, `ggplot2`, `dplyr`.

## Citation

If you use this code or data, please cite the accompanying manuscript.
