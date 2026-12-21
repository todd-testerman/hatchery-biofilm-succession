# Whole-raceway permutation p values for the ANCOM-BC2 model of age in days (with script 44, the p values
# in Figure 5 and Supplementary Table S13).
#
# ANCOM-BC2 fits each genus only on the swabs where its count is non-zero (log 0 becomes NA). For 42 of
# the 280 genera the raceway variance is estimated at zero, so the model p value comes from ordinary
# regression on swabs (df = non-zero swabs - 2), not from a raceway-level test. The permutation test
# below keeps the raceway as the unit for every genus.
#
# What this does:
#   1. Rebuilds the ANCOM-BC2 analysis of script 19 step by step (same feature table, stage-1
#      iteration, bias E-M, stage-2 fits) and checks that LFC and W match the output of script 19.
#   2. Keeps ANCOM-BC2's own test statistic W for every genus, and replaces its reference distribution:
#      age labels are permuted between whole raceways (all swabs of a raceway move together; 17 raceways),
#      each genus is re-fitted with the same mixed model, and W is recomputed. The sample-specific bias
#      estimates (theta), the variance of the bias term and the variance regulariser are held at their
#      estimated values.
#   3. p = (number of permutations with |W| >= |observed W|, plus 1) / (permutations + 1), two-sided.
#   4. Genera with p <= P_REFINE in the first pass get a second, independent and larger set of
#      permutations, and their reported p comes from that second set only.
#   5. A permutation p is an estimate. If the 95% Monte Carlo interval of a genus's p puts its Holm
#      decision on both sides of 0.05, the genus gets a third, independent set of B3 permutations and its
#      reported p comes from that set only. This only sharpens the estimate; the test is unchanged.
#      Script 44 does the same for genera near the Benjamini-Hochberg cut-off, the correction the paper
#      uses. The Holm-adjusted columns are not used in the paper.
# Set the environment variable PERM_RESUME=1 to reuse the first two passes saved in
# outputs/ancombc2_age_permutation_passes1_2.csv and run only step 5 (the first two passes take about 80 min).
# The test is valid whatever the model does internally (singular or not), because the same procedure is
# applied to the observed and the permuted labels and raceways are the units being permuted.
# Writes ancombc2_age_permutation_genus.csv and ancombc2_age_permutation_summary.csv.
#
# Usage: Rscript 29_ancombc2_raceway_permutation.R [B first pass, default 9999] [B refine, default 99999]

suppressPackageStartupMessages({ library(phyloseq); library(lme4); library(parallel) })

args <- commandArgs(trailingOnly = TRUE)
B1 <- if (length(args) >= 1) as.integer(args[1]) else 9999L
B2 <- if (length(args) >= 2) as.integer(args[2]) else 99999L
B3 <- if (length(args) >= 3) as.integer(args[3]) else 999999L
P_REFINE <- 0.002
SEED <- 123

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL

# --- Feature table, exactly as in 19_ancombc2_age_continuous.R ---
ps <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))$ws_clean
sd <- data.frame(sample_data(ps))
sd$Raceway <- factor(as.character(sd$Raceway))
sd$Age_days <- as.numeric(as.character(sd$Maturity_Days))
tt <- as.data.frame(as(tax_table(ps), "matrix"))
otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu <- t(otu)
otu <- otu[, rownames(sd)]
m <- rowsum(otu, tt$Genus)
m <- m[rowMeans(m > 0) >= 0.10, ]
ref <- read.csv(file.path(OUT, "ancombc2_age_continuous_genus.csv"))
stopifnot(ncol(m) == 123, nlevels(sd$Raceway) == 17, nrow(m) == 280, setequal(rownames(m), ref$taxon),
          all(tapply(sd$Age_days, sd$Raceway, function(x) length(unique(x))) == 1))
n_tax <- nrow(m); n_samp <- ncol(m)

# --- ANCOM-BC2 primary analysis, rebuilt (ANCOMBC 2.8.0: .iter_remle, .bias_em, stage 2) ---
o <- log(m); o[is.infinite(o)] <- NA
y <- o - rowMeans(o, na.rm = TRUE)
x <- model.matrix(~ Age_days, sd)
CTRL <- lmerControl(calc.derivs = FALSE)
fit_all <- function(theta) lapply(seq_len(n_tax), function(i) {
  d <- data.frame(y_crt = y[i, ] - theta, sd)
  suppressWarnings(suppressMessages(lmer(y_crt ~ Age_days + (1 | Raceway), data = d)))
})
theta <- rep(0, n_samp); fits <- fit_all(theta); beta <- t(sapply(fits, fixef)); eps <- 100; it <- 0
while (eps > 0.01 && it < 20) {
  fits <- fit_all(theta); bn <- t(sapply(fits, fixef))
  yh <- t(sapply(fits, function(f) { v <- setNames(rep(0, n_samp), colnames(y)); ft <- fitted(f); v[names(ft)] <- ft; v }))
  tn <- colMeans(y - yh, na.rm = TRUE)
  eps <- sqrt(sum((bn - beta)^2) + sum((tn - theta)^2)); it <- it + 1
  beta <- bn; theta <- tn
}
cat("stage-1 iterations:", it, " final eps:", signif(eps, 3), "\n")
var1 <- t(sapply(fits, function(f) diag(as.matrix(vcov(f)))))
bias <- t(sapply(1:2, function(k) ANCOMBC:::.bias_em(beta = beta[, k], var_hat = var1[, k], tol = 1e-5, max_iter = 100)))
beta1 <- t(t(beta) - bias[, "delta_em"])
th <- matrix(NA, n_tax, n_samp)
for (i in seq_len(n_tax)) th[i, ] <- y[i, ] - rowSums(t(t(x) * beta1[i, ]))
theta_hat <- colMeans(th, na.rm = TRUE)
fits2 <- fit_all(theta_hat)
vd <- unname(bias[2, "var_delta"])
v_obs <- sapply(fits2, function(f) vcov(f)[2, 2])
s02 <- unname(quantile(v_obs + vd + 2 * sqrt(v_obs * vd), 0.05))
W_of <- function(b, v) b / sqrt(v + vd + 2 * sqrt(v * vd) + s02)
obs <- data.frame(taxon = rownames(m), lfc_rep = sapply(fits2, function(f) fixef(f)[2]), W_rep = NA,
                  singular = sapply(fits2, isSingular),
                  var_raceway = sapply(fits2, function(f) as.data.frame(VarCorr(f))$vcov[1]),
                  n_nonzero_swabs = rowSums(!is.na(y)),
                  n_raceways_nonzero = apply(y, 1, function(r) length(unique(sd$Raceway[!is.na(r)]))),
                  n_ages_nonzero = apply(y, 1, function(r) length(unique(sd$Age_days[!is.na(r)]))))
obs$W_rep <- W_of(obs$lfc_rep, v_obs)
chk <- merge(obs, ref[, c("taxon", "lfc", "W")], by = "taxon")
cat("replication check, max |LFC diff|:", signif(max(abs(chk$lfc_rep - chk$lfc)), 3),
    " max |W diff|:", signif(max(abs(chk$W_rep - chk$W)), 3), "\n")
stopifnot(max(abs(chk$lfc_rep - chk$lfc)) < 1e-6, max(abs(chk$W_rep - chk$W)) < 1e-6)

# --- Permutation machinery ---
rw_levels <- levels(sd$Raceway)
rw_age <- tapply(sd$Age_days, sd$Raceway, function(z) z[1])[rw_levels]
TX <- lapply(seq_len(n_tax), function(i) {
  k <- which(!is.na(y[i, ]))
  list(y = unname(y[i, k] - theta_hat[k]), rw = droplevels(sd$Raceway[k]), rwi = as.integer(sd$Raceway[k]))
})
# W for the genera in `ids` under one assignment of ages to the 17 raceways. A labelling under which a
# genus has no variation in age among its non-zero swabs gives no slope; W is defined as 0 there.
W_lab <- function(lab, ids) vapply(ids, function(i) {
  t <- TX[[i]]; a <- lab[t$rwi]
  if (length(unique(a)) < 2) return(0)
  f <- tryCatch(suppressWarnings(suppressMessages(
    lme4::lmer(yy ~ a + (1 | rw), data = data.frame(yy = t$y, a = a, rw = t$rw), control = CTRL))),
    error = function(e) NULL)
  if (is.null(f) || length(lme4::fixef(f)) < 2) return(0)
  v <- as.matrix(stats::vcov(f))[2, 2]
  unname(lme4::fixef(f)[2]) / sqrt(v + vd + 2 * sqrt(v * vd) + s02)
}, numeric(1))
W_obs <- W_lab(unname(rw_age), seq_len(n_tax))
stopifnot(max(abs(W_obs - obs$W_rep)) < 1e-6)

t0 <- Sys.time(); invisible(W_lab(sample(unname(rw_age)), seq_len(n_tax)))
cat("one permutation of all 280 genera, one core:", round(as.numeric(Sys.time() - t0, units = "secs"), 2), "s\n")

cl <- makeCluster(N_CL)
invisible(clusterEvalQ(cl, suppressPackageStartupMessages(library(lme4))))
clusterExport(cl, c("TX", "CTRL", "vd", "s02", "W_lab"))
run_perms <- function(P, ids) {
  blocks <- split(seq_len(nrow(P)), ceiling(seq_len(nrow(P)) / 200))
  res <- parLapplyLB(cl, lapply(blocks, function(b) P[b, , drop = FALSE]), function(Pb, ids)
    do.call(rbind, lapply(seq_len(nrow(Pb)), function(b) W_lab(Pb[b, ], ids))), ids = ids, chunk.size = 1)
  do.call(rbind, res)
}
P12 <- file.path(OUT, "ancombc2_age_permutation_passes1_2.csv")
RESUME <- identical(Sys.getenv("PERM_RESUME"), "1") && file.exists(P12)

if (RESUME) {
  prev <- read.csv(P12)
  prev <- prev[match(rownames(m), prev$taxon), ]
  stopifnot(!anyNA(prev$taxon), max(abs(prev$W - W_obs)) < 1e-9)
  n_perm <- prev$n_perm; n_ge <- prev$n_perm_ge; p_perm <- prev$p_perm; p1 <- prev$p_perm_first_pass
  ids2 <- which(as.logical(prev$refined))
  cat("resumed passes 1 and 2 from the saved file:", sum(n_perm == B1), "genera at", B1, "and", length(ids2), "at", B2, "
")
} else {
  # First pass: the same B1 labellings for every genus
  set.seed(SEED)
  P1 <- t(replicate(B1, sample(unname(rw_age))))
  t0 <- Sys.time()
  Wp1 <- run_perms(P1, seq_len(n_tax))
  cat("first pass:", B1, "permutations x", n_tax, "genera in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min\n")
  colnames(Wp1) <- rownames(m)
  saveRDS(list(W_obs = setNames(W_obs, rownames(m)), W_perm = Wp1, labellings = P1, raceways = rw_levels),
          file.path(OUT, "ancombc2_age_permutation_W.rds"))
  n_ge1 <- colSums(abs(Wp1) >= matrix(abs(W_obs) - 1e-12, nrow(Wp1), n_tax, byrow = TRUE))
  p1 <- (n_ge1 + 1) / (B1 + 1)

  # Second pass for the smallest p-values: independent labellings, more of them
  ids2 <- which(p1 <= P_REFINE)
  n_perm <- rep(B1, n_tax); n_ge <- n_ge1; p_perm <- p1
  if (length(ids2) > 0 && B2 > 0) {
    set.seed(SEED + 1)
    P2 <- t(replicate(B2, sample(unname(rw_age))))
    t0 <- Sys.time()
    Wp2 <- run_perms(P2, ids2)
    cat("second pass:", B2, "permutations x", length(ids2), "genera in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min\n")
    n_ge2 <- colSums(abs(Wp2) >= matrix(abs(W_obs[ids2]) - 1e-12, nrow(Wp2), length(ids2), byrow = TRUE))
    n_perm[ids2] <- B2; n_ge[ids2] <- n_ge2; p_perm[ids2] <- (n_ge2 + 1) / (B2 + 1)
  }
  write.csv(data.frame(taxon = rownames(m), W = W_obs, n_perm = n_perm, n_perm_ge = n_ge, p_perm = p_perm,
                       p_perm_first_pass = p1, refined = seq_len(n_tax) %in% ids2), P12, row.names = FALSE)
}

# Third pass: genera whose Holm decision at 0.05 is within Monte Carlo error
holm_mult <- n_tax - rank(p_perm, ties.method = "min") + 1
ci <- t(sapply(seq_len(n_tax), function(i) binom.test(n_ge[i], n_perm[i])$conf.int))
ids3 <- which(pmin(1, ci[, 1] * holm_mult) < 0.05 & pmin(1, ci[, 2] * holm_mult) >= 0.05)
cat("genera with a Holm decision inside Monte Carlo error:", if (length(ids3)) paste(rownames(m)[ids3], collapse = ", ") else "none", "
")
if (length(ids3) > 0 && B3 > 0) {
  set.seed(SEED + 2)
  P3 <- t(replicate(B3, sample(unname(rw_age))))
  t0 <- Sys.time()
  Wp3 <- run_perms(P3, ids3)
  cat("third pass:", B3, "permutations x", length(ids3), "genera in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min
")
  n_ge3 <- colSums(abs(Wp3) >= matrix(abs(W_obs[ids3]) - 1e-12, nrow(Wp3), length(ids3), byrow = TRUE))
  cat("before the third pass:", paste(sprintf("%s p = %.3g (%d of %d)", rownames(m)[ids3], p_perm[ids3], n_ge[ids3], n_perm[ids3]), collapse = "; "), "
")
  n_perm[ids3] <- B3; n_ge[ids3] <- n_ge3; p_perm[ids3] <- (n_ge3 + 1) / (B3 + 1)
}
stopCluster(cl)

res <- data.frame(taxon = rownames(m), W = W_obs, n_perm = n_perm, n_perm_ge = n_ge, p_perm = p_perm,
                  p_perm_first_pass = p1, refined = seq_len(n_tax) %in% ids2,
                  refined_third_pass = seq_len(n_tax) %in% ids3)
res$q_holm_perm <- p.adjust(res$p_perm, method = "holm")
res$q_BH_perm <- p.adjust(res$p_perm, method = "BH")
res <- merge(res, obs[, c("taxon", "singular", "var_raceway", "n_nonzero_swabs", "n_raceways_nonzero", "n_ages_nonzero")], by = "taxon")
res <- merge(res, ref[, c("taxon", "lfc", "se", "lfc_10d", "se_10d", "ci_lo_10d", "ci_hi_10d", "direction", "df",
                          "p", "q_holm", "q_BH", "passed_ss")], by = "taxon")
names(res)[names(res) == "p"] <- "p_model"; names(res)[names(res) == "q_holm"] <- "q_holm_model"
names(res)[names(res) == "q_BH"] <- "q_BH_model"; names(res)[names(res) == "df"] <- "df_model"
res <- res[order(res$p_perm, -abs(res$W)), ]
write.csv(res, file.path(OUT, "ancombc2_age_permutation_genus.csv"), row.names = FALSE)

summ <- data.frame(
  stat = c("genera", "raceways", "swabs", "permutations_first_pass", "permutations_second_pass", "genera_refined",
           "permutations_third_pass", "genera_third_pass",
           "singular_fits", "model_df_above_15", "holm_lt_0.05_model", "holm_lt_0.05_permutation",
           "BH_lt_0.05_permutation", "p_lt_0.05_model", "p_lt_0.05_permutation", "p_lt_0.01_model",
           "p_lt_0.01_permutation", "expected_by_chance_at_0.05", "spearman_log_p_model_vs_permutation"),
  value = c(n_tax, 17, n_samp, B1, B2, length(ids2), B3, length(ids3), sum(res$singular), sum(res$df_model > 15.0001),
            sum(res$q_holm_model < 0.05), sum(res$q_holm_perm < 0.05), sum(res$q_BH_perm < 0.05),
            sum(res$p_model < 0.05), sum(res$p_perm < 0.05), sum(res$p_model < 0.01), sum(res$p_perm < 0.01),
            0.05 * n_tax, cor(log(res$p_model), log(res$p_perm), method = "spearman")))
write.csv(summ, file.path(OUT, "ancombc2_age_permutation_summary.csv"), row.names = FALSE)
print(summ)
print(head(res[, c("taxon", "lfc_10d", "W", "df_model", "singular", "n_nonzero_swabs", "n_raceways_nonzero",
                   "p_model", "q_holm_model", "n_perm", "n_perm_ge", "p_perm", "q_holm_perm", "q_BH_perm")], 20),
      digits = 3, row.names = FALSE)
cat("done\n")
