# Alpha diversity (observed ASVs, Shannon, Faith's PD) and bacterial load (16S rRNA gene copies by qPCR)
# in linear mixed models with a random intercept for raceway; Kenward-Roger degrees of freedom throughout.
# Writes the s1b_*.csv tables (Supplementary Table S9, alpha diversity contrasts in the text) and the
# s1c_*.csv tables (bacterial load against age). The Holm-adjusted columns are not used in the paper;
# Supplementary Table S9 applies Benjamini-Hochberg to p_unadj.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(emmeans); library(btools) })
emm_options(lmer.df = "kenward-roger")

# ---------------------------------------------------------------------------
# Alpha diversity (same rarefied table and estimators as the Rmd)
# ---------------------------------------------------------------------------
alpha <- estimate_richness(phy_wall_swabs_rarefy, measures = c("Observed", "Shannon"))
rownames(alpha) <- sample_names(phy_wall_swabs_rarefy)
pd <- estimate_pd(phy_wall_swabs_rarefy)
alpha$PD <- if (all(rownames(alpha) %in% rownames(pd))) pd[rownames(alpha), "PD"] else pd$PD
alpha <- cbind(meta[rownames(alpha), c("Raceway", "Age", "Age_days", "Stage")], alpha)

parse_contrast <- function(x) {
  lv <- gsub("Age", "", trimws(strsplit(as.character(x), " - ")[[1]]))
  lv
}

model_rows <- list(); pair_rows <- list(); emm_rows <- list(); agg_rows <- list()
for (v in c("Observed", "Shannon", "PD")) {
  f <- as.formula(paste(v, "~ Age + (1 | Raceway)"))
  m <- lmerTest::lmer(f, data = alpha, REML = TRUE)
  av <- anova(m, ddf = "Kenward-Roger")
  vc <- as.data.frame(VarCorr(m))
  model_rows[[v]] <- data.frame(
    metric = v, omnibus_F = av$`F value`, omnibus_numDF = av$NumDF, omnibus_denDF = av$DenDF,
    omnibus_p = av$`Pr(>F)`, var_raceway = vc$vcov[vc$grp == "Raceway"],
    var_residual = vc$vcov[vc$grp == "Residual"],
    ICC = vc$vcov[vc$grp == "Raceway"] / sum(vc$vcov), singular = isSingular(m))

  em <- emmeans(m, ~ Age)
  emm_rows[[v]] <- data.frame(metric = v, as.data.frame(em))
  pw <- as.data.frame(pairs(em, adjust = "holm"))
  lv <- t(sapply(pw$contrast, parse_contrast))
  pw$group1 <- lv[, 1]; pw$group2 <- lv[, 2]
  pw$metric <- v
  # Holm within the day 9 and the day 65 contrasts (not used in the paper)
  pw$is_day9_family  <- pw$group1 == "9" | pw$group2 == "9"
  pw$is_day65_family <- pw$group1 == "65" | pw$group2 == "65"
  pw$p_holm_day9_family <- NA; pw$p_holm_day65_family <- NA
  pw$p_unadj <- as.data.frame(pairs(em, adjust = "none"))$p.value
  pw$p_holm_day9_family[pw$is_day9_family]   <- p.adjust(pw$p_unadj[pw$is_day9_family], "holm")
  pw$p_holm_day65_family[pw$is_day65_family] <- p.adjust(pw$p_unadj[pw$is_day65_family], "holm")
  pair_rows[[v]] <- pw

  # One value per raceway (mean of swabs), ordinary linear model on n = 17 (not used in the paper)
  rm <- alpha %>% group_by(Raceway, Age) %>% summarise(y = mean(.data[[v]]), .groups = "drop")
  lm1 <- lm(y ~ Age, data = rm)
  pr <- as.data.frame(pairs(emmeans(lm1, ~ Age), adjust = "holm"))
  lv2 <- t(sapply(pr$contrast, parse_contrast))
  agg_rows[[v]] <- data.frame(metric = v, group1 = lv2[, 1], group2 = lv2[, 2],
                              estimate = pr$estimate, df = pr$df, p_holm = pr$p.value,
                              omnibus_p = anova(lm1)$`Pr(>F)`[1])
}
out_csv(bind_rows(model_rows), "s1b_alpha_lmm_omnibus.csv")
out_csv(bind_rows(emm_rows), "s1b_alpha_lmm_emmeans.csv")
out_csv(bind_rows(pair_rows) %>% select(metric, group1, group2, estimate, SE, df, t.ratio,
                                         p_unadj, p_holm_all15 = p.value, p_holm_day9_family,
                                         p_holm_day65_family),
        "s1b_alpha_lmm_pairwise.csv")
out_csv(bind_rows(agg_rows), "s1b_alpha_raceway_means_lm_pairwise.csv")

# ---------------------------------------------------------------------------
# Bacterial load (qPCR)
# ---------------------------------------------------------------------------
q <- meta[sample_names(phy_wall_swabs_clean), ]
q$Copies_16S <- as.numeric(as.character(q$X16S_Copies))
q <- q[!is.na(q$Copies_16S), ]
q$log_copies <- log10(q$Copies_16S)

mq <- lmerTest::lmer(log_copies ~ Age_days + (1 | Raceway), data = q, REML = TRUE)
cf <- summary(mq, ddf = "Kenward-Roger")$coefficients
vcq <- as.data.frame(VarCorr(mq))
mqf <- lmerTest::lmer(log_copies ~ Age + (1 | Raceway), data = q, REML = TRUE)
avf <- anova(mqf, ddf = "Kenward-Roger")
emq <- as.data.frame(emmeans(mqf, ~ Age))

rq <- q %>% group_by(Raceway) %>%
  summarise(Age_days = first(Age_days), Stage = first(Stage), n = n(),
            median_copies = median(Copies_16S), .groups = "drop")
sp <- cor.test(rq$Age_days, log10(rq$median_copies), method = "spearman", exact = FALSE)
wx <- wilcox.test(log10(median_copies) ~ Stage, data = rq, exact = TRUE)
med_early <- median(rq$median_copies[rq$Stage == "Early"])
med_late  <- median(rq$median_copies[rq$Stage == "Late"])

qpcr_out <- data.frame(
  stat = c("lmm_slope_log10_per_day", "lmm_slope_SE", "lmm_slope_df_KR", "lmm_slope_p_KR",
           "fold_change_per_10_days", "lmm_var_raceway", "lmm_var_residual",
           "lmm_age_factor_F", "lmm_age_factor_p_KR",
           "raceway_median_spearman_rho", "raceway_median_spearman_p",
           "raceway_median_wilcox_W", "raceway_median_wilcox_p_exact",
           "median_of_raceway_medians_early", "median_of_raceway_medians_late",
           "late_over_early_fold", "n_swabs", "n_raceways"),
  value = c(cf["Age_days", "Estimate"], cf["Age_days", "Std. Error"], cf["Age_days", "df"],
            cf["Age_days", "Pr(>|t|)"], 10^(10 * cf["Age_days", "Estimate"]),
            vcq$vcov[vcq$grp == "Raceway"], vcq$vcov[vcq$grp == "Residual"],
            avf$`F value`, avf$`Pr(>F)`,
            sp$estimate, sp$p.value, wx$statistic, wx$p.value,
            med_early, med_late, med_late / med_early, nrow(q), nrow(rq)))
out_csv(qpcr_out, "s1c_qpcr_lmm_and_raceway_medians.csv")
out_csv(rq, "s1c_qpcr_raceway_medians.csv")
out_csv(emq %>% mutate(copies_backtransformed = 10^emmean), "s1c_qpcr_age_factor_emmeans.csv")
