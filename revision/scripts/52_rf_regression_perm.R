# Random forest regression on age in days: permutation test and importance (Supplementary Figure 6).
#  1. Reproduce the leave-one-raceway-out (LORO) regression from reanalysis 05b exactly
#     (same features, folds, seeds, ntree 750, mtry 31) and assert R2 / MAE match s1h.
#  2. Permutation null: age labels shuffled among whole raceways (200 shuffles), full LORO refit
#     for each, p = (1 + #null >= observed) / (1 + reps).
#  3. One regression fit to all 123 swabs for the importance plot (Supplementary Figure 6),
#     with per-fold importance from the observed LORO run for the stability count.

suppressPackageStartupMessages({ library(tidyverse); library(randomForest); library(rsample)
  library(parallel); library(microViz); library(ggtext) })

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL
SEED <- 123; NTREE <- 750; MTRY <- 31; NULL_REPS <- 200
ital <- function(x) ifelse(grepl("^[A-Z][a-z]+$", x) & !x %in% c("Other", "Chloroplast", "Mitochondria"), paste0("*", x, "*"), x)

rfd <- readRDS(file.path(REAN, "cache", "rf_data.rds"))
X <- as.matrix(rfd$rf.data[, -1]); meta <- rfd$rf_meta
stopifnot(ncol(X) == 1006, nrow(X) == 123, identical(rownames(meta), rownames(rfd$rf.data)))
days <- meta$Age_days; rw <- as.character(meta$Raceway)
tax <- rfd$tax; tax$feature <- make.names(rownames(tax))

# Folds exactly as rf_helpers::loro_folds
df <- data.frame(row = seq_along(rw), Raceway = rw)
set.seed(SEED)
f <- group_vfold_cv(df, group = Raceway, v = length(unique(rw)))
folds <- lapply(f$splits, function(s) list(tr = s$in_id, te = setdiff(seq_along(rw), s$in_id),
                                           held = unique(rw[setdiff(seq_along(rw), s$in_id)])))
stopifnot(length(folds) == 17)

loro_reg <- function(X, y, folds, seed, keep_imp = FALSE) {
  res <- lapply(seq_along(folds), function(k) {
    set.seed(seed + k)
    m <- randomForest::randomForest(x = X[folds[[k]]$tr, , drop = FALSE], y = y[folds[[k]]$tr],
                                    ntree = 750, mtry = 31)
    list(pred = data.frame(idx = folds[[k]]$te, pred_num = predict(m, X[folds[[k]]$te, , drop = FALSE]),
                           held_out = folds[[k]]$held),
         imp = if (keep_imp) m$importance[, 1] else NULL)
  })
  pred <- do.call(rbind, lapply(res, `[[`, "pred")); pred <- pred[order(pred$idx), ]
  list(pred = pred, imp = lapply(res, `[[`, "imp"))
}
r2  <- function(obs, pred) 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
mae <- function(obs, pred) mean(abs(obs - pred))

# 1. Observed
t0 <- Sys.time()
obs <- loro_reg(X, days, folds, SEED, keep_imp = TRUE)
obs_r2 <- r2(days[obs$pred$idx], obs$pred$pred_num); obs_mae <- mae(days[obs$pred$idx], obs$pred$pred_num)
ref <- read.csv(file.path(REAN, "s1h_rf_regression_age_summary.csv"))
stopifnot(abs(obs_r2 - ref$value[ref$stat == "swab_R2"]) < 1e-9,
          abs(obs_mae - ref$value[ref$stat == "swab_MAE_days"]) < 1e-9)
cat(sprintf("observed reproduced: R2 %.4f, MAE %.3f days (%.1f s)\n", obs_r2, obs_mae,
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# 2. Null: ages shuffled among whole raceways
rw_u <- unique(rw); age_rw <- days[match(rw_u, rw)]
set.seed(SEED)
label_sets <- replicate(NULL_REPS, sample(age_rw), simplify = FALSE)
cl <- makeCluster(N_CL)
clusterEvalQ(cl, library(randomForest))
clusterExport(cl, c("X", "rw", "rw_u", "folds", "loro_reg", "r2", "mae", "label_sets"))
null <- parLapply(cl, seq_along(label_sets), function(b) {
  yb <- label_sets[[b]][match(rw, rw_u)]
  r <- loro_reg(X, yb, folds, 100000 + 1000 * b)
  c(rep = b, R2 = r2(yb[r$pred$idx], r$pred$pred_num), MAE = mae(yb[r$pred$idx], r$pred$pred_num))
})
stopCluster(cl)
null <- as.data.frame(do.call(rbind, null))
write.csv(null, file.path(OUT, "rf_regression_loro_permutation_null.csv"), row.names = FALSE)
summ <- data.frame(
  stat = c("swab_R2", "swab_MAE_days", "null_reps", "null_R2_mean", "null_R2_q95", "null_R2_max",
           "null_MAE_mean", "null_MAE_min", "p_R2", "p_MAE", "min_possible_p"),
  value = c(obs_r2, obs_mae, nrow(null), mean(null$R2), quantile(null$R2, 0.95), max(null$R2),
            mean(null$MAE), min(null$MAE),
            (1 + sum(null$R2 >= obs_r2 - 1e-12)) / (nrow(null) + 1),
            (1 + sum(null$MAE <= obs_mae + 1e-12)) / (nrow(null) + 1), 1 / (nrow(null) + 1)))
write.csv(summ, file.path(OUT, "rf_regression_loro_permutation_summary.csv"), row.names = FALSE)
print(summ)

# 3. Full-data regression fit for importance (IncNodePurity), plus per-fold stability
set.seed(SEED)
rf_full <- randomForest(x = X, y = days, ntree = NTREE, mtry = MTRY)
imp <- data.frame(feature = rownames(rf_full$importance), IncNodePurity = rf_full$importance[, 1]) %>%
  left_join(tax %>% select(feature, Family, Genus), by = "feature") %>%
  arrange(desc(IncNodePurity)) %>% mutate(rank = row_number())
top25_folds <- lapply(obs$imp, function(v) names(sort(v, decreasing = TRUE))[1:25])
imp$n_loro_folds_in_top25 <- sapply(imp$feature, function(f) sum(sapply(top25_folds, function(t) f %in% t)))
write.csv(imp, file.path(OUT, "rf_regression_full_data_importance_all.csv"), row.names = FALSE)
imp25 <- imp[1:25, ]
write.csv(imp25, file.path(OUT, "rf_regression_full_data_top25.csv"), row.names = FALSE)
write.csv(imp25 %>% count(Family, name = "n_in_top25") %>% arrange(desc(n_in_top25)),
          file.path(OUT, "rf_regression_full_data_top25_family_counts.csv"), row.names = FALSE)
write.csv(data.frame(stat = c("OOB_pct_var_explained", "OOB_MSE", "ntree", "mtry", "n_swabs",
                              "top25_in_all_17_folds"),
                     value = c(100 * tail(rf_full$rsq, 1), tail(rf_full$mse, 1), NTREE, MTRY, nrow(X),
                               sum(imp25$n_loro_folds_in_top25 == 17))),
          file.path(OUT, "rf_regression_full_data_summary.csv"), row.names = FALSE)

# Supplementary Figure 6 is drawn from the CSV above by 52b_sfig6_regression_plot.R
source(file.path(SCRIPTS, "52b_sfig6_regression_plot.R"))
cat(sprintf("done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
