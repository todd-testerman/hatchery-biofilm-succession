# Shared random forest inputs and helpers for 05b_rf_age_holdout_and_regression.R.
# Sourced after 00_setup.R.
suppressPackageStartupMessages({ library(randomForest); library(rsample) })

NTREE <- 750; MTRY <- 31

rfd <- readRDS(file.path(CACHE, "rf_data.rds"))
X_all <- as.matrix(rfd$rf.data[, -1])
y_all <- factor(as.character(rfd$rf.data$response), levels = c("Early", "Late"))
rf_meta <- rfd$rf_meta
stopifnot(identical(rownames(rf_meta), rownames(rfd$rf.data)), ncol(X_all) == 1006)
tax <- rfd$tax; tax$feature <- make.names(rownames(tax))

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
bal_acc <- function(truth, pred) mean(c(mean(pred[truth == "Early"] == "Early"),
                                        mean(pred[truth == "Late"] == "Late")))
auc_mw <- function(truth, prob) {
  r <- rank(prob); n1 <- sum(truth == "Late"); n0 <- sum(truth == "Early")
  (sum(r[truth == "Late"]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# One random forest fit on training rows, predictions for test rows
fit_fold <- function(X, y, tr, te, seed, keep_imp = FALSE) {
  set.seed(seed)
  m <- randomForest::randomForest(x = X[tr, , drop = FALSE], y = y[tr], ntree = NTREE, mtry = MTRY)
  if (is.factor(y)) {
    pr <- predict(m, X[te, , drop = FALSE], type = "prob")[, "Late"]
    cl <- as.character(predict(m, X[te, , drop = FALSE], type = "response"))
    pred <- data.frame(idx = te, pred = cl, prob_late = pr)
  } else {
    pred <- data.frame(idx = te, pred_num = predict(m, X[te, , drop = FALSE]))
  }
  list(pred = pred, imp = if (keep_imp) m$importance[, 1] else NULL)
}

# Leave-one-raceway-out folds via rsample::group_vfold_cv (v = number of raceways)
loro_folds <- function(raceway) {
  df <- data.frame(row = seq_along(raceway), Raceway = raceway)
  set.seed(SEED)
  f <- group_vfold_cv(df, group = Raceway, v = length(unique(raceway)))
  lapply(f$splits, function(s) list(tr = s$in_id, te = setdiff(seq_along(raceway), s$in_id),
                                    held = unique(raceway[setdiff(seq_along(raceway), s$in_id)])))
}

# Full LORO run for one label vector (run sequentially inside one worker)
loro_once <- function(X, y, folds, seed, keep_imp = FALSE) {
  res <- lapply(seq_along(folds), function(k)
    fit_fold(X, y, folds[[k]]$tr, folds[[k]]$te, seed + k, keep_imp))
  pred <- do.call(rbind, lapply(seq_along(res), function(k)
    cbind(res[[k]]$pred, fold = k, held_out = folds[[k]]$held)))
  pred <- pred[order(pred$idx), ]
  list(pred = pred, imp = lapply(res, `[[`, "imp"))
}

summ_class <- function(pred, y) {
  truth <- as.character(y[pred$idx])
  c(accuracy = mean(pred$pred == truth), balanced_accuracy = bal_acc(truth, pred$pred),
    auc = auc_mw(truth, pred$prob_late))
}
