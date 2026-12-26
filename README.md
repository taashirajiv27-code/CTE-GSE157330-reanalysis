# CTE gene expression re-analysis (GEO GSE157330)

This is an independent, age-adjusted re-analysis of public bulk RNA-seq from post-mortem prefrontal cortex (Brodmann area 9) in chronic traumatic encephalopathy (CTE). It compares early-stage CTE (CTEM, n = 13) and late-stage CTE (CTES, n = 53) with controls who had repetitive head impacts but no CTE pathology (RHIN, n = 10).

The data come from Labadorf A, et al. *Inflammation and neuronal gene expression changes differ in early versus late chronic traumatic encephalopathy brain.* BMC Medical Genomics 2023;16:49. doi:10.1186/s12920-023-01471-5. This repository re-analyses that published dataset. It makes no claim of new data.

Author: Taashi Rajiv

## Pipeline

| Step | Script | Output |
|---|---|---|
| 1. Raw counts to matrix and sample sheet | `prepare_inputs.py` | `counts_matrix.csv` (not committed), `sample_sheet.csv` |
| 2. GEO sample characteristics | `read_geo_samples.py <series_matrix.txt.gz>` | `geo_sample_info.csv` |
| 3. Covariate table | `make_metadata.py` | `metadata.csv` (age, RIN, batch), `metadata_group_summary.csv` |
| 4. Differential expression (PyDESeq2) | `cte_deseq2_pipeline_v2.py` | `results_deseq2/` |
| 5. Filter Enrichr exports | `filter_enrichr.py` | `enrichr_results_NEW/*_significant.csv`, `*_cellcycle.csv`, `summary_all_files.csv` |
| 6. Figures | `python make_figures.py <input folder> figures` | `figures/fig1`–`fig5` |

Enrichr (web) was run on the CTES strict up and strict down gene lists from the `with_covariates` model, using `results_deseq2/background_CTES_with_covariates.txt` as the background. The libraries were GO Biological Process 2026, KEGG 2026, Reactome Pathways 2024 and WikiPathways 2024 Human.

## Models

- `condition_only`: `~ condition`
- `with_covariates` (**primary**): `~ age_at_death + RIN + batch + condition`
- `with_surrogates` (sensitivity only): covariates + 2 surrogate variables + condition

Significance is Benjamini–Hochberg padj < 0.05. Positive log2FoldChange means higher in CTE than in controls.

## Key numbers (primary model)

| Comparison | Significant genes | Down | Up |
|---|---|---|---|
| CTES vs RHIN | 998 | 777 | 221 |
| CTEM vs RHIN | 19 | 18 | 1 |

See `results_deseq2/model_comparison.csv` for how adjustment changes the results, and `enrichr_results_NEW/summary_all_files.csv` for the pathway summary.

## Reproducing

1. Download `GSE157330_all_htseq_counts_InterNERev.csv.gz` and `GSE157330_series_matrix.txt.gz` from [GEO GSE157330](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157330).
2. Set `RAW_PATH` in `prepare_inputs.py` to where you saved the counts file.
3. Install dependencies with `pip install -r requirements.txt`, then run the scripts in the order above.

The raw counts and `counts_matrix.csv` are left out because of their size; both can be rebuilt from GEO.

## Robustness checks and comparison with the original study

| Script / file | What it does |
|---|---|
| `robustness/scores.py` | Ribosomal, oxidative-phosphorylation and cell-type marker scores; models vs group, age, RIN, batch |
| `robustness/power.py` | 25 random subsamples of 13 late-CTE donors vs the 10 controls (seed 2026) |
| `robustness/make_robustness_figures.py` | Figure 6 and Figure S1 (PCA) |
| `robustness/labadorf_comparison.json` | Gene-level agreement with the original authors' results (OSF osf.io/guepa) |
| `robustness/score_effects_ci.csv`, `sample_scores.csv`, `power_subsample_results.csv` | Outputs |

Agreement with the original study (late CTE vs controls): 946 of the 998 genes significant in the original at FDR < 0.1, 951 of 956 matched genes in the same direction, log2 fold-change correlation r = 0.98.
