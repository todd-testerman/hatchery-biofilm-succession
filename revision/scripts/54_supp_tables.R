# Supplementary Tables S1-S13, from the reanalysis and revision tables, written to
# revision/tables/Supplementary_Tables_revised.xlsx. Benjamini-Hochberg is the only multiple-comparison
# correction, and age is modelled in days.
#   S1-S4 pairwise PERMANOVA; S5-S8 dispersion; S9 alpha diversity; S10 overall PERMANOVA;
#   S11 depth below the waterline and raceway within age; S12 sensitivity;
#   S13 differential abundance against age in days.

suppressPackageStartupMessages({ library(tidyverse); library(openxlsx) })
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL
outd <- OUT
rd <- function(f, dir = REAN) read.csv(file.path(dir, f), check.names = FALSE)
MET  <- c(Bray = "Bray-Curtis", Jaccard = "Jaccard", wUniFrac = "Weighted UniFrac", uUniFrac = "Unweighted UniFrac")
SHORT <- c(Bray = "Bray-Curtis", Jaccard = "Jaccard", wUniFrac = "Weighted UniFra", uUniFrac = "Unweighted UniF")

xl <- file.path(REV, "tables", "Supplementary_Tables_revised.xlsx")
dir.create(dirname(xl), showWarnings = FALSE)

wb <- createWorkbook(); bold <- createStyle(textDecoration = "bold")
new_sheet <- function(sheet, title, desc) {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, title, startRow = 1); addStyle(wb, sheet, bold, rows = 1, cols = 1)
  writeData(wb, sheet, desc, startRow = 2)
}
put_df <- function(sheet, df, row, label = NULL) {
  if (!is.null(label)) { writeData(wb, sheet, label, startRow = row); addStyle(wb, sheet, bold, rows = row, cols = 1); row <- row + 1 }
  writeData(wb, sheet, df, startRow = row, headerStyle = bold)
  setColWidths(wb, sheet, cols = seq_len(ncol(df)), widths = "auto")
  row + nrow(df) + 2
}
pair_order <- function(p) { x <- do.call(rbind, strsplit(p, " vs ")); order(as.numeric(x[, 1]), as.numeric(x[, 2])) }
tax_label <- function(t) gsub("_", " ", sub(" (Kingdom|Phylum|Class|Order|Family)$", " (\\L\\1)", t, perl = TRUE))

# --- S1-S4: pairwise PERMANOVA, exact raceway-level tests, BH across 15 comparisons ---
# The smallest BH-adjusted p a comparison can reach: lowering any other p can only lower a comparison's
# BH value, so the floor is BH applied with every comparison at its own minimum attainable p.
pw <- rd("s1a_permanova_pairwise_raceway_exact.csv") %>% filter(subset == "all")
floors <- c()
for (i in seq_along(MET)) {
  m <- names(MET)[i]; d <- pw %>% filter(metric == m)
  stopifnot(nrow(d) == 15)
  d$p_bh <- p.adjust(d$p_exact, "BH"); d$bh_floor <- p.adjust(d$min_possible_p, "BH")
  stopifnot(all(d$p_bh >= d$bh_floor - 1e-9), all(d$p_bh >= 0.05))
  floors <- c(floors, min(d$bh_floor))
  d <- d[pair_order(d$pair), ] %>%
    transmute(Comparison = pair, `Raceways (first age)` = raceways_a, `Raceways (second age)` = raceways_b,
              Swabs = swabs, `Pseudo-F` = round(F_swab, 2), R2 = round(R2_swab, 3),
              `p (exact)` = round(p_exact, 4), `Minimum attainable p` = round(min_possible_p, 4),
              `p (BH)` = round(p_bh, 4), `Minimum attainable p (BH)` = round(bh_floor, 4),
              `At minimum attainable p` = ifelse(p_exact <= min_possible_p + 1e-9, "yes", "no"))
  sh <- sprintf("S%d %s PERMANOVA", i, SHORT[m])
  new_sheet(sh, sprintf("Supplementary Table %d: Pairwise PERMANOVA at the raceway level (%s)", i, MET[m]),
            paste("Age labels permuted among whole raceways, p from exact enumeration of all raceway labelings.",
                  "Pseudo-F and R2 from the swab-level model. Benjamini-Hochberg (BH) correction across 15 comparisons.",
                  "Minimum attainable p is the smallest p possible with the number of raceways compared;",
                  "minimum attainable p (BH) is the smallest BH-adjusted p the comparison could reach,",
                  "with every comparison at its own minimum."))
  put_df(sh, d, 4)
}
cat(sprintf("S1-S4 BH floor: %.4f\n", min(floors)))

# --- S5-S8: dispersion on raceway centroids, test among the six ages only ---
AGES <- c("9", "23", "38", "53", "65", "80")
n_rw <- rd("s0_design_table_by_age.csv") %>% transmute(Age = as.character(Age), Raceways = n_raceways)
bd <- rd("s1a_betadisper_raceway_centroids.csv") %>% filter(subset == "all")
stopifnot(all(bd$omnibus_age_p[bd$metric %in% names(MET)] > 0.05))
for (i in seq_along(MET)) {
  m <- names(MET)[i]; b <- bd %>% filter(metric == m)
  per_age <- tibble(Age = AGES, `Mean distance to age centroid` = round(unlist(b[paste0("dist_day", AGES)]), 4)) %>%
    left_join(n_rw, by = "Age") %>% select(Age, Raceways, everything())
  tests <- tibble(Test = "Among the six ages", F = round(b$omnibus_age_F, 2), p = round(b$omnibus_age_p, 4))
  sh <- sprintf("S%d %s BetaDisp", i + 4, SHORT[m])
  new_sheet(sh, sprintf("Supplementary Table %d: Beta dispersion at the raceway level (%s)", i + 4, MET[m]),
            paste("Distance of each raceway centroid to its age centroid (betadisper, bias-adjusted), 17 raceways.",
                  "Test among ages by 9,999 permutations."))
  r <- put_df(sh, per_age, 4)
  put_df(sh, tests, r)
}
cat(sprintf("S5-S8 dispersion among ages: p = %.2f to %.2f\n", min(bd$omnibus_age_p[bd$metric %in% names(MET)]),
            max(bd$omnibus_age_p[bd$metric %in% names(MET)])))

# --- S9: alpha diversity, linear mixed models, BH across 15 contrasts ---
om <- rd("s1b_alpha_lmm_omnibus.csv"); pr <- rd("s1b_alpha_lmm_pairwise.csv")
sh <- "S9 Alpha Diversity"
new_sheet(sh, "Supplementary Table 9: Alpha diversity comparisons between ages (linear mixed models)",
          paste("Model: metric ~ age + (1 | raceway), Kenward-Roger degrees of freedom. Pairwise contrasts by emmeans,",
                "Benjamini-Hochberg (BH) correction across all 15 contrasts. ICC = share of residual variance between raceways."))
r <- 4
for (mm in c("Observed", "Shannon", "PD")) {
  lab <- c(Observed = "Observed ASVs", Shannon = "Shannon diversity", PD = "Faith's PD")[mm]
  o <- om %>% filter(metric == mm) %>%
    transmute(`Omnibus F` = round(omnibus_F, 2), `df` = sprintf("%d, %.1f", omnibus_numDF, omnibus_denDF),
              p = round(omnibus_p, 4), `Raceway ICC` = round(ICC, 2))
  r <- put_df(sh, o, r, label = lab)
  p <- pr %>% filter(metric == mm) %>% mutate(p_bh = p.adjust(p_unadj, "BH")) %>%
    transmute(Comparison = paste(group1, "vs", group2), Estimate = round(estimate, 3), SE = round(SE, 3),
              df = round(df, 1), t = round(t.ratio, 2), `p (unadjusted)` = round(p_unadj, 4),
              `p (BH, 15 contrasts)` = round(p_bh, 4))
  p <- p[pair_order(p$Comparison), ]
  r <- put_df(sh, p, r)
}
sh_bh <- pr %>% filter(metric == "Shannon") %>% mutate(p_bh = p.adjust(p_unadj, "BH")) %>% filter(group1 == 9)
stopifnot(nrow(sh_bh) == 5, all(sh_bh$p_bh < 0.05))
cat(sprintf("S9 Shannon day 9 vs later, BH: %.3f to %.3f\n", min(sh_bh$p_bh), max(sh_bh$p_bh)))
for (mm in c("Observed", "PD")) stopifnot(all(p.adjust(pr$p_unadj[pr$metric == mm], "BH") >= 0.05))

# --- S10: overall PERMANOVA by age at the raceway level ---
mn <- rd("s1a_permanova_restricted_raceway_perm.csv") %>% filter(subset == "all")
ag <- rd("s1a_permanova_raceway_aggregated_adonis2_mantel.csv") %>% filter(subset == "all", profile == "centroid")
s10 <- mn %>% select(metric, age_as, F, R2, p) %>%
  pivot_wider(names_from = age_as, values_from = c(F, R2, p)) %>%
  left_join(ag %>% select(metric, factor_R2, factor_p, cont_R2, cont_p), by = "metric") %>%
  mutate(metric = recode(metric, !!!c(MET, Aitchison = "Aitchison (supplementary metric)"))) %>%
  transmute(Metric = metric,
            `Age as factor: pseudo-F` = round(F_factor, 2), `R2` = round(R2_factor, 3), `p` = round(p_factor, 4),
            `Age in days: pseudo-F` = round(F_continuous, 2), `R2 ` = round(R2_continuous, 3), `p ` = round(p_continuous, 4),
            `Raceway centroids (n = 17), factor R2` = round(factor_R2, 3), `p  ` = round(factor_p, 4),
            `Raceway centroids, days R2` = round(cont_R2, 3), `p   ` = round(cont_p, 4))
sh <- "S10 Overall PERMANOVA"
new_sheet(sh, "Supplementary Table 10: PERMANOVA by biofilm age at the raceway level",
          paste("Swab-level pseudo-F with age labels permuted among whole raceways (9,999 permutations; all swabs from a raceway",
                "always share one label). Also shown: adonis2 on the 17 raceway centroids."))
put_df(sh, s10, 4)

# --- S11: depth below the waterline, permutations within raceway (dispersion columns not included) ---
dp <- rd("depth_permanova_within_raceway.csv", dir = outd) %>%
  mutate(metric = recode(metric, !!!c(MET, Aitchison = "Aitchison (supplementary metric)"))) %>%
  transmute(Metric = metric, Swabs = n_swabs, Raceways = n_raceways,
            `Depth R2` = round(depth_R2, 3), `Depth p (within raceway)` = round(depth_p_within_raceway, 4),
            `Depth R2 after raceway` = round(depth_after_raceway_R2, 3),
            `p (within raceway) ` = round(depth_after_raceway_p_within_raceway, 4),
            `Age R2` = round(age_R2, 3), `Raceway within age R2` = round(raceway_within_age_R2, 3))
sh <- "S11 Depth and raceway"
new_sheet(sh, "Supplementary Table 11: Depth below the waterline and raceway identity, with restricted permutations",
          paste("Swabs with a recorded depth. Depth labels permuted only among swabs of the same raceway (9,999 permutations).",
                "Raceway within age R2 from D ~ age + raceway, with raceway labels permuted within ages."))
put_df(sh, dp, 4)

# --- S12: sensitivity subsets, PERMANOVA only ---
lab_sub <- c(all = "All raceways (17)", no_day53 = "Without the day 53 raceways (13)", untreated_only = "Untreated raceways only (6)")
s12 <- rd("s1a_permanova_restricted_raceway_perm.csv") %>% filter(metric %in% names(MET)) %>%
  group_by(subset, age_as) %>% summarise(p = sprintf("%.4f to %.4f", min(p), max(p)), .groups = "drop") %>%
  pivot_wider(names_from = age_as, values_from = p) %>%
  mutate(subset = factor(subset, levels = names(lab_sub))) %>% arrange(subset) %>%
  transmute(Subset = lab_sub[as.character(subset)], `PERMANOVA p, age as factor (4 metrics)` = factor,
            `PERMANOVA p, age in days (4 metrics)` = continuous)
sh <- "S12 Sensitivity"
new_sheet(sh, "Supplementary Table 12: PERMANOVA by biofilm age in raceway subsets",
          paste("Same test as Supplementary Table 10, repeated without the four day 53 raceways (all with active columnaris disease)",
                "and with the six untreated raceways only (two each at days 9, 23, and 65). With six raceways the exact test",
                "cannot go below p = 0.067."))
put_df(sh, s12, 4)

# --- S13: differential abundance against age in days ---
pg <- rd("ancombc2_age_permutation_genus_v2.csv", dir = outd)
stopifnot(nrow(pg) == 280, sum(pg$q_BH_perm < 0.05) == 19, all(pg$n_perm[pg$p_perm_before_fourth_pass <= 0.01] >= 99999))
s13 <- pg %>% arrange(p_perm, p_model) %>%
  transmute(Taxon = tax_label(taxon), Direction = direction, `LFC per 10 days` = round(lfc_10d, 3), SE = round(se_10d, 3),
            `95% CI` = sprintf("%.3f to %.3f", ci_lo_10d, ci_hi_10d),
            `p (whole-raceway permutation)` = signif(p_perm, 3), Permutations = n_perm,
            `q (BH, permutation)` = round(q_BH_perm, 4),
            `Significant (labelled in Figure 5)` = ifelse(q_BH_perm < 0.05, "yes", ""),
            `Swabs with the genus` = n_nonzero_swabs, `Raceways with the genus` = n_raceways_nonzero,
            `Model df` = round(df_model, 1), `p (model)` = signif(p_model, 3),
            `Singular fit (raceway variance 0)` = ifelse(singular, "yes", ""),
            `Passed pseudo-count sensitivity` = ifelse(passed_ss, "yes", "no"))
sh <- "S13 Differential abundance"
new_sheet(sh, "Supplementary Table 13: Differential abundance against biofilm age in days",
          paste("ANCOM-BC2, age in days + (1 | raceway), genus level, 17 raceways, 123 swabs, 280 genera. LFC is natural log per 10 days;",
                "the 95% CI uses the model's t quantile and is not adjusted for multiple testing.",
                "Primary p: ANCOM-BC2's statistic W compared with its distribution when age labels are permuted among whole raceways",
                sprintf("(all swabs from a raceway always share one label), p = (b + 1) / (B + 1); 9,999 permutations per genus, 99,999 for the %d genera with", sum(pg$n_perm >= 99999)),
                "a first-pass p of 0.01 or less, and 999,999 for unclassified Cyclobacteriaceae. BH adjusts across all 280 genera.",
                sprintf("Genera with BH q < 0.05 (false discovery rate of 5%%; %d genera) are reported as changing with age.", sum(pg$q_BH_perm < 0.05)),
                "Model p (Satterthwaite df) is shown for reference only: for the 42 singular fits the raceway variance was estimated",
                "at zero and the model p uses swab-level df. Sorted by permutation p."))
put_df(sh, s13, 4)
addStyle(wb, sh, createStyle(textDecoration = "italic"), rows = 4 + which(grepl("^[A-Z][a-z]+$", s13$Taxon) & s13$Taxon != "Chloroplast"), cols = 1)
stopifnot(sum(pg$singular) == 42)
saveWorkbook(wb, xl, overwrite = TRUE)
cat("sheets:", paste(names(wb), collapse = " | "), "\ndone\n")
