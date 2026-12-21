# ANCOM-BC2 differential abundance against biofilm age in days: fix = Age_days (continuous),
# rand = (1 | Raceway), genus level, all 17 raceways, prv_cut 0.10, struc_zero FALSE, pseudo_sens TRUE,
# neg_lb TRUE. The feature table pools ASVs by the Genus column and keeps genera present in at least 10%
# of swabs (280 genera). LFC is natural log per day; the outputs also give it per 10 days.
# Writes ancombc2_age_continuous_genus.csv and ancombc2_age_continuous_summary.csv. Scripts 29 and 44
# replace the model p values with whole-raceway permutation p values. The Holm columns are not used in
# the paper.

suppressPackageStartupMessages({ library(phyloseq); library(tidyverse); library(microViz); library(ANCOMBC) })

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL
SEED <- 123

ps <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))$ws_clean
sd <- data.frame(sample_data(ps))
sd$Raceway <- factor(as.character(sd$Raceway))
sd$Age_days <- as.numeric(as.character(sd$Maturity_Days))
stopifnot(nsamples(ps) == 123, nlevels(sd$Raceway) == 17,
          all(tapply(sd$Age_days, sd$Raceway, function(x) length(unique(x))) == 1))

tt <- as.data.frame(as(tax_table(ps), "matrix"))
otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu <- t(otu)
m <- rowsum(otu, tt$Genus)
tx <- matrix(rownames(m), ncol = 1, dimnames = list(rownames(m), "Genus"))
ps_g <- tax_filter(phyloseq(otu_table(m, taxa_are_rows = TRUE), tax_table(tx), sample_data(sd)),
                   min_prevalence = 1/10, verbose = FALSE)
stopifnot(ntaxa(ps_g) == 280)

set.seed(SEED)
fit <- ancombc2(data = ps_g, tax_level = NULL, fix_formula = "Age_days", rand_formula = "(1 | Raceway)",
                p_adj_method = "holm", pseudo_sens = TRUE, prv_cut = 0.10, lib_cut = 0,
                struc_zero = FALSE, neg_lb = TRUE, alpha = 0.05, n_cl = N_CL,
                global = FALSE, pairwise = FALSE, dunnet = FALSE, trend = FALSE, verbose = FALSE)
r <- fit$res

recover_df <- function(W, p) {
  if (is.na(W) || is.na(p)) return(NA_real_)
  uniroot(function(df) 2 * pt(abs(W), df, lower.tail = FALSE) - p, c(0.5, 1e5), tol = 1e-10)$root
}
res <- data.frame(taxon = r$taxon, lfc = r$lfc_Age_days, se = r$se_Age_days, W = r$W_Age_days,
                  p = r$p_Age_days, q_holm = r$q_Age_days, passed_ss = r$passed_ss_Age_days) %>%
  mutate(q_BH = p.adjust(p, method = "BH")) %>%
  rowwise() %>% mutate(df = recover_df(W, p)) %>% ungroup() %>%
  mutate(lfc_10d = 10 * lfc, se_10d = 10 * se,
         ci_lo_10d = lfc_10d - qt(0.975, df) * se_10d, ci_hi_10d = lfc_10d + qt(0.975, df) * se_10d,
         direction = ifelse(lfc > 0, "Increases with age", "Decreases with age")) %>%
  arrange(p)
write.csv(res, file.path(OUT, "ancombc2_age_continuous_genus.csv"), row.names = FALSE)

est <- res %>% filter(!is.na(lfc))
summ <- data.frame(
  stat = c("genera_tested", "genera_with_estimate", "holm_q_lt_0.05", "BH_q_lt_0.05", "raw_p_lt_0.05",
           "raw_p_lt_0.05_expected_by_chance", "smallest_p", "smallest_q_BH", "holm_threshold_smallest_p",
           "passed_pseudo_count_check"),
  value = c(nrow(res), nrow(est), sum(est$q_holm < 0.05, na.rm = TRUE), sum(est$q_BH < 0.05),
            sum(est$p < 0.05), 0.05 * nrow(res), min(est$p), min(est$q_BH), 0.05 / nrow(res),
            sum(est$passed_ss, na.rm = TRUE)))
write.csv(summ, file.path(OUT, "ancombc2_age_continuous_summary.csv"), row.names = FALSE)
print(summ)
print(as.data.frame(head(res %>% select(taxon, lfc_10d, ci_lo_10d, ci_hi_10d, p, q_holm, q_BH, passed_ss), 15)),
      digits = 3)
cat("done\n")
