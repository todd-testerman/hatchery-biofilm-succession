# Succession and Shifting Identities in Freshwater, Built Environment Biofilm Communities

Code for Testerman et al. (2026).

## Overview

This study examines the temporal dynamics of microbial biofilm communities on surfaces within an indoor rainbow trout (*Oncorhynchus mykiss*) hatchery. Wall swabs from epoxy-coated concrete raceways were collected from biofilms 9 to 80 days old, and community composition was profiled by 16S rRNA gene (V4 region) amplicon sequencing. The analysis uses 123 wall swabs from 17 raceways at six ages (9, 23, 38, 53, 65 and 80 days).

## What changed in the revision

The analyses for the revised paper are in `reanalysis/` and `revision/`. They differ from the first submission in three ways:

- **The raceway is the experimental unit.** Each raceway held biofilm of a single age, so swabs from one raceway are subsamples, not replicates. PERMANOVA p values come from permuting age labels among whole raceways (9,999 permutations), with exact pairwise tests between ages. Alpha diversity and 16S rRNA gene copies are compared with linear mixed models with a random intercept for raceway and Kenward-Roger degrees of freedom. Differential abundance uses ANCOM-BC2 with a raceway random effect, and its p values also come from permuting ages among whole raceways. The random forest is evaluated by leave-one-raceway-out cross-validation, with a permutation test that shuffles ages among whole raceways.
- **Age is in days throughout.** The early and late grouping of the first submission is no longer used. ANCOM-BC2 and the random forest model age in days as a continuous variable.
- **Benjamini-Hochberg is the only multiple-comparison correction.**

The swab-level code and results of the first submission are superseded. This applies to the Wilcoxon tests with Holm correction, ANCOM-BC (early vs late) and the random forest classifier in `Updated_2021_markdown_for_pub.Rmd`; to the CSV files in the repository root (`*_perm_results.csv`, `pairwise_*_perm_results.csv`, `*_wilcox_ws.csv`, `faith_ttest_ws.csv`); to `Figure_5_ancomBC.png`, `Figure_6_important_taxa.png` and `SFigure_5_RF_25_asvs.png` in `Figures_all_maturity_days/`; and to `2021_markdown.Rmd`, `Updated_2021_markdown.Rmd` and `Material_Comparison.Rmd`. They are kept for the record. The Rmd is still the source of the figures listed below.

## Repository layout

| Path | Contents |
|------|----------|
| `mapping_file_all_runs.txt` | Sample metadata for the 289 samples kept after quality control |
| `qiime2/commands.sh` | QIIME 2 command log, reconstructed from the provenance of the input artifacts |
| `qiime2/sample_runs.tsv` | Sequencing run of each sample (the runs were denoised separately) |
| `reanalysis/scripts/` | Shared setup (`00_setup.R`), design tables, PERMANOVA, mixed models, random forest regression |
| `reanalysis/*.csv` | Tables written by the reanalysis scripts that the paper uses |
| `revision/scripts/` | Figures 1, 4, 5 and 6, Supplementary Figure 6, ANCOM-BC2, supplementary tables, numbers quoted in the text |
| `revision/outputs/` | Tables written by the revision scripts |
| `revision/figures/` | Figures written by the revision scripts (PNG) |
| `Updated_2021_markdown_for_pub.Rmd` | Figures 2 and 3 and Supplementary Figures 2 to 5, 7 and 8 (written to `Figures_all_maturity_days/`) |
| `sessionInfo.txt` | R and package versions |

## Input data

The QIIME 2 artifacts that the R code reads are not included. They are regenerated from the reads in the NCBI Sequence Read Archive, BioProject PRJNA1477683, with QIIME 2 2022.2 by following `qiime2/commands.sh`. In brief:

- Each MiSeq run denoised separately with DADA2 `denoise-paired`: forward and reverse reads truncated at 250 bases, no trimming, maximum expected errors 2, consensus chimera removal, independent sample inference.
- Taxonomy from a naive Bayes classifier trained on SILVA 138 (SSURef NR99, prepared with RESCRIPt and trimmed to the 515F/806R region), confidence 0.7. The classifier was trained in QIIME 2 2021.4.
- Phylogeny from `align-to-tree-mafft-fasttree`, midpoint rooted.
- The three runs merged into one table after keeping the 289 samples used in the study.

Of 528 samples sequenced, 289 passed quality control (more than 8,000 16S rRNA gene copies by qPCR and more than 8,000 reads). The SRA `sample_name` of each sample is the sample ID used in QIIME 2 and in `mapping_file_all_runs.txt`. SRA holds 287 of the 289; the other two are fish tissue samples outside this study. Samples removed in quality control are not on SRA. DADA2 learns its error model from each run, so a table rebuilt from the SRA reads may differ slightly from the one analysed; `commands.sh` explains this in more detail.

Place the outputs in the repository root before running the R code:

```
table-all-runs.qza
taxonomy-sv-all-runs.qza
phylogeny/rooted_tree.qza
```

## Running the analysis

R 4.4.1 was used (package versions in `sessionInfo.txt`). Run every script with `Rscript`; each finds the repository from its own location, so the working directory does not matter. Run them in this order, since later scripts read earlier outputs.

```
Rscript reanalysis/scripts/01_design_tables.R
Rscript reanalysis/scripts/02_permanova_raceway.R
Rscript reanalysis/scripts/03_alpha_qpcr.R
Rscript reanalysis/scripts/05b_rf_age_holdout_and_regression.R
Rscript revision/scripts/10_depth_within_raceway.R
Rscript revision/scripts/14_fig1_fig4_italics.R
Rscript revision/scripts/19_ancombc2_age_continuous.R
Rscript revision/scripts/21_fcolumnare_by_raceway.R
Rscript revision/scripts/24_sphingomonadaceae_raceway_means.R
Rscript revision/scripts/33_unique_asv_by_raceway.R
Rscript revision/scripts/29_ancombc2_raceway_permutation.R
Rscript revision/scripts/44_ancombc2_age_bh_refine.R
Rscript revision/scripts/45_genus_lineages_day9_share.R
Rscript revision/scripts/52_rf_regression_perm.R
Rscript revision/scripts/53_fig5_fig6.R
Rscript revision/scripts/54_supp_tables.R
```

`00_setup.R` is sourced by every reanalysis script. On its first run it builds `reanalysis/cache/phyloseq_objects.rds` (the 123 wall swabs, plus the copy rarefied to 8,000 reads) and the distance matrices, and later scripts reuse them. The random seed is 123 throughout.

Scripts 19, 29, 44 and 52 use several worker processes. Set the number of worker processes with the environment variable `N_CORES` (default: all cores but one); the results do not depend on it. Approximate run times on 24 cores: 7 minutes for `01_design_tables.R` the first time (building the cache), 2 minutes each for 10, 19 and 52, about 90 minutes for 29 and 35 minutes for 44, and under a minute for each of the others. Scripts 29 and 44 are the long ones: 29 refits the ANCOM-BC2 model for each of 280 genera under 9,999 whole-raceway permutations, then 99,999 and 999,999 for the genera whose result depends on it, and 44 adds 99,999 permutations for the genera near the Benjamini-Hochberg cut-off. Scripts 19, 29 and 44 also write Holm-adjusted columns, which the paper does not use; it uses the Benjamini-Hochberg columns. With the environment variable `PERM_RESUME=1`, script 29 reuses the first two passes saved in `revision/outputs/ancombc2_age_permutation_passes1_2.csv` and runs only the third.

`Rscript revision/scripts/session_info.R` rewrites `sessionInfo.txt`.

To redraw Figures 2 and 3 and Supplementary Figures 2 to 5, 7 and 8, knit `Updated_2021_markdown_for_pub.Rmd` from the repository root.

## Figures and tables

| Paper | Script | File |
|-------|--------|------|
| Figure 1 | `revision/scripts/14_fig1_fig4_italics.R` | `revision/figures/Figure_1_barplots_landscape_italic.png` |
| Figure 2 | `Updated_2021_markdown_for_pub.Rmd` | `Figures_all_maturity_days/Figure_2_beta_div.png` |
| Figure 3 | `Updated_2021_markdown_for_pub.Rmd` | `Figures_all_maturity_days/Figure_3_alpha_div.png` |
| Figure 4 | `revision/scripts/14_fig1_fig4_italics.R` | `revision/figures/Figure_4_upset_plots_genus_italic.png` |
| Figure 5 | `revision/scripts/53_fig5_fig6.R` (from 19, 29, 44) | `revision/figures/Figure_5_ancombc2_age.png` |
| Figure 6 | `revision/scripts/53_fig5_fig6.R` | `revision/figures/Figure_6_raceway_trajectories.png` |
| Supplementary Figure 1 | Raceway diagram (drawing, no code) | |
| Supplementary Figure 2 | `Updated_2021_markdown_for_pub.Rmd` | `Figures_all_maturity_days/SFigure_1_tailscreen_barplots.png` |
| Supplementary Figure 3 | `Updated_2021_markdown_for_pub.Rmd` | `Figures_all_maturity_days/SFigure_2_baffle_barplots.png` |
| Supplementary Figure 4 | `Updated_2021_markdown_for_pub.Rmd` | `Figures_all_maturity_days/SFigure_3_PCA_biplot.png` |
| Supplementary Figure 5 | `Updated_2021_markdown_for_pub.Rmd` | `Figures_all_maturity_days/SFigure_4_upset_plots_class.png` |
| Supplementary Figure 6 | `revision/scripts/52_rf_regression_perm.R` and `52b_sfig6_regression_plot.R` | `revision/figures/SFigure_6_RF_regression_25_asvs.png` |
| Supplementary Figure 7 | `Updated_2021_markdown_for_pub.Rmd` | `Figures_all_maturity_days/SFigure_6_Fc_boxplot.png` |
| Supplementary Figure 8 | `Updated_2021_markdown_for_pub.Rmd` | `Figures_all_maturity_days/SFigure_7_Fp_boxplot.png` |
| Supplementary Tables S1 to S13 | `revision/scripts/54_supp_tables.R` | workbook in `revision/tables/` (not tracked); the tables it reads are below |

The Rmd writes its supplementary figures under their first-submission numbers; the table gives the number each has in the revised paper.

Supplementary tables, by source:

| Tables | Content | Source |
|--------|---------|--------|
| S1 to S4 | Pairwise PERMANOVA between ages, four metrics | `reanalysis/s1a_permanova_pairwise_raceway_exact.csv` (02) |
| S5 to S8 | Dispersion of raceway centroids | `reanalysis/s1a_betadisper_raceway_centroids.csv` (02), `reanalysis/s0_design_table_by_age.csv` (01) |
| S9 | Alpha diversity mixed models | `reanalysis/s1b_alpha_lmm_omnibus.csv`, `s1b_alpha_lmm_pairwise.csv` (03) |
| S10 | Overall PERMANOVA | `reanalysis/s1a_permanova_restricted_raceway_perm.csv`, `s1a_permanova_raceway_aggregated_adonis2_mantel.csv` (02) |
| S11 | Depth below the waterline, raceway within age | `revision/outputs/depth_permanova_within_raceway.csv` (10) |
| S12 | Sensitivity analyses | `reanalysis/s1a_permanova_restricted_raceway_perm.csv` (02) |
| S13 | Differential abundance against age in days | `revision/outputs/ancombc2_age_permutation_genus_v2.csv` (19, 29, 44) |

Numbers quoted in the text:

| Result | Source |
|--------|--------|
| qPCR medians by age | `reanalysis/s0_qpcr_medians_by_age.csv` (01) |
| Bacterial load against age (mixed model, fold change per 10 days) | `reanalysis/s1c_*.csv` (03) |
| Alpha diversity contrasts | `reanalysis/s1b_*.csv` (03) |
| Random forest regression (R squared, mean absolute error, permutation p) | `reanalysis/s1h_*.csv` (05b), `revision/outputs/rf_regression_*.csv` (52) |
| ANCOM-BC2 genera (19 at a false discovery rate of 5%) | `revision/outputs/ancombc2_age_permutation_summary_v2.csv` (44) |
| ASVs unique to one age (Figure 4) | `revision/outputs/figure4_seed123_counts.csv` (14) |
| Unique ASVs within single raceways | `revision/outputs/unique_asv_by_raceway.csv` (33) |
| Sphingomonadaceae and Saprospiraceae by raceway | `revision/outputs/sphingomonadaceae_saprospiraceae_raceway_means.csv` (24) |
| Genus lineages, genus means by raceway, day 9 share of the early taxa | `revision/outputs/genus_lineages_280.csv`, `genus_raceway_means_280.csv`, `day9_founder_share.csv` (45) |
| *Flavobacterium columnare* by raceway | `revision/outputs/fcolumnare_by_raceway.csv` (21) |
| Class and genus composition, *F. columnare* and *F. psychrophilum* by age | `Updated_2021_markdown_for_pub.Rmd` |

Script numbers are not consecutive.

## Key package versions

R 4.4.1, phyloseq 1.50.0, qiime2R 0.99.6, microViz 0.12.6, microbiome 1.28.0, vegan 2.6-8, permute 0.9-7, lme4 1.1-35.5, lmerTest 3.1-3, pbkrtest 0.5.3, emmeans 2.0.3, ANCOMBC 2.8.0, randomForest 4.7-1.2, rsample 1.2.1, ComplexUpset 1.3.3, MicrobiotaProcess 1.18.0, tidyverse 2.0.0, ggplot2 3.5.1. The full list is in `sessionInfo.txt`.

## License

The code is released under the MIT License (see `LICENSE`).

## Authors

- Todd Testerman, University of Connecticut
- Stacy King, Riverence Provisions (posthumous)
- Timothy J. Welch, USDA-ARS NCCCWA
- Gregory D. Wiens, USDA-ARS NCCCWA
- Joerg Graf, University of Connecticut
