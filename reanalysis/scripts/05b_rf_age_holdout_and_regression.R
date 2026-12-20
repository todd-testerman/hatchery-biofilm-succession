# Random forest regression on age in days with leave-one-raceway-out cross-validation (s1h_*.csv), and
# leave-one-age-out classification (s1e_*.csv, not used in the paper). ntree 750, mtry 31.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))
source(file.path(REAN, "scripts", "rf_helpers.R"))

# ---------------------------------------------------------------------------
# Leave-one-age-out (train on five ages, classify the held-out age); not used in the paper
# ---------------------------------------------------------------------------
age_vec <- as.character(rf_meta$Age_days)
loao <- lapply(AGES, function(a) {
  te <- which(age_vec == a); tr <- which(age_vec != a)
  r <- fit_fold(X_all, y_all, tr, te, SEED + as.integer(a))
  cbind(r$pred, held_age = a)
})
loao <- do.call(rbind, loao); loao$truth <- as.character(y_all[loao$idx])
loao_age <- loao %>% group_by(held_age) %>%
  summarise(stage = first(truth), n = n(), n_correct = sum(pred == truth),
            accuracy = mean(pred == truth), mean_prob_late = mean(prob_late), .groups = "drop")
loao_age <- rbind(loao_age, data.frame(held_age = "pooled", stage = NA, n = nrow(loao),
                                       n_correct = sum(loao$pred == loao$truth),
                                       accuracy = mean(loao$pred == loao$truth),
                                       mean_prob_late = bal_acc(loao$truth, loao$pred)))
names(loao_age)[names(loao_age) == "mean_prob_late"] <- "mean_prob_late_or_pooled_bal_acc"
out_csv(loao_age, "s1e_rf_leave_one_age_out.csv")

# ---------------------------------------------------------------------------
# Random forest regression on age (days), leave-one-raceway-out
# ---------------------------------------------------------------------------
rw_all <- as.character(rf_meta$Raceway); days <- rf_meta$Age_days
folds_all <- loro_folds(rw_all)
reg <- lapply(seq_along(folds_all), function(k) {
  r <- fit_fold(X_all, days, folds_all[[k]]$tr, folds_all[[k]]$te, SEED + k)
  cbind(r$pred, held_out = folds_all[[k]]$held)
})
reg <- do.call(rbind, reg); reg <- reg[order(reg$idx), ]
reg$actual <- days[reg$idx]; reg$gap <- reg$pred_num - reg$actual
reg_rw <- reg %>% group_by(held_out) %>%
  summarise(actual = first(actual), pred_mean = mean(pred_num), gap = mean(gap), .groups = "drop") %>%
  left_join(raceway_table %>% transmute(held_out = as.character(Raceway), Disease, Treated), by = "held_out")
r2 <- function(obs, pred) 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
gap_dis <- summary(lm(gap ~ actual + Disease, data = reg_rw))$coefficients
gap_trt <- summary(lm(gap ~ actual + Treated, data = reg_rw))$coefficients
reg_sum <- data.frame(
  stat = c("swab_MAE_days", "swab_R2", "raceway_MAE_days", "raceway_R2", "cor_actual_vs_gap_raceway",
           "gap_Disease_coef_adj_age", "gap_Disease_p", "gap_Treated_coef_adj_age", "gap_Treated_p",
           "gap_Disease_wilcox_p_unadjusted", "gap_Treated_wilcox_p_unadjusted"),
  value = c(mean(abs(reg$gap)), r2(reg$actual, reg$pred_num), mean(abs(reg_rw$gap)),
            r2(reg_rw$actual, reg_rw$pred_mean), cor(reg_rw$actual, reg_rw$gap),
            gap_dis["DiseaseDiseased", "Estimate"], gap_dis["DiseaseDiseased", "Pr(>|t|)"],
            gap_trt["TreatedTreated", "Estimate"], gap_trt["TreatedTreated", "Pr(>|t|)"],
            wilcox.test(gap ~ Disease, data = reg_rw, exact = TRUE)$p.value,
            wilcox.test(gap ~ Treated, data = reg_rw, exact = TRUE)$p.value))
out_csv(reg_sum, "s1h_rf_regression_age_summary.csv")
out_csv(reg_rw, "s1h_rf_regression_age_per_raceway.csv")
out_csv(reg %>% mutate(SampleID = rownames(rf_meta)[idx]), "s1h_rf_regression_age_predictions.csv")

