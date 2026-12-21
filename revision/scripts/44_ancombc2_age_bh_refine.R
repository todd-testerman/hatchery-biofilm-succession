# Fourth permutation pass for the ANCOM-BC2 model of age in days (Figure 5, Supplementary Table S13).
#
# The paper reports genera at a false discovery rate of 5% (Benjamini-Hochberg). Script 29 refined only
# genera with first-pass p <= 0.002. The BH cut-off falls near p = 0.0036, where p values from 9,999
# permutations have a Monte Carlo standard error of about 0.0006, so genera near the cut-off need more
# permutations for a stable BH list.
#
# What this does: every genus with p <= P_REFINE4 (0.01) that still rests on the 9,999 first-pass
# permutations gets an independent set of 99,999 permutations (seed 126), and its reported p comes from
# that set only. Same test statistic, same whole-raceway permutation, same held bias terms as script 29.
# Genera already refined by script 29 keep their values. A Monte Carlo check then flags any genus whose
# BH decision lies within the 95% interval of its p. Writes ancombc2_age_permutation_genus_v2.csv,
# ancombc2_age_permutation_summary_v2.csv and ancombc2_age_permutation_v2_top.csv. The Holm columns are
# not used in the paper.
#
# Usage: Rscript 44_ancombc2_age_bh_refine.R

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

prev <- read.csv(file.path(OUT, "ancombc2_age_permutation_genus.csv"))
prev <- prev[match(rownames(m), prev$taxon), ]
stopifnot(!anyNA(prev$taxon), max(abs(prev$W - W_obs)) < 1e-9)
P_REFINE4 <- 0.01; B4 <- 99999L
ids4 <- which(prev$p_perm <= P_REFINE4 & prev$n_perm == B1)
cat("genera refined in the fourth pass:", length(ids4), "\n")
set.seed(SEED + 3)
P4 <- t(replicate(B4, sample(unname(rw_age))))
t0 <- Sys.time()
Wp4 <- run_perms(P4, ids4)
cat("fourth pass:", B4, "permutations x", length(ids4), "genera in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min\n")
stopCluster(cl)
n_ge4 <- colSums(abs(Wp4) >= matrix(abs(W_obs[ids4]) - 1e-12, nrow(Wp4), length(ids4), byrow = TRUE))
res <- prev
res$p_perm_before_fourth_pass <- res$p_perm
res$refined_fourth_pass <- seq_len(n_tax) %in% ids4
res$n_perm[ids4] <- B4; res$n_perm_ge[ids4] <- n_ge4; res$p_perm[ids4] <- (n_ge4 + 1) / (B4 + 1)
res$q_holm_perm <- p.adjust(res$p_perm, method = "holm")
res$q_BH_perm <- p.adjust(res$p_perm, method = "BH")
# Monte Carlo check on the BH decision: 95% interval of each p against the BH cut-off
ci <- t(sapply(seq_len(n_tax), function(i) binom.test(res$n_perm_ge[i], res$n_perm[i])$conf.int))
k <- sum(res$q_BH_perm < 0.05); cut <- 0.05 * k / n_tax
res$p_mc_lo <- ci[, 1]; res$p_mc_hi <- ci[, 2]
res$bh_decision_within_mc_error <- (ci[, 1] <= cut & ci[, 2] > cut)
res <- res[order(res$p_perm, -abs(res$W)), ]
write.csv(res, file.path(OUT, "ancombc2_age_permutation_genus_v2.csv"), row.names = FALSE)
summ <- data.frame(stat = c("genera", "fourth_pass_genera", "fourth_pass_permutations", "holm_lt_0.05", "BH_lt_0.05",
                            "BH_lt_0.05_before", "BH_cutoff_p", "BH_decisions_within_mc_error", "p_lt_0.05", "p_lt_0.01",
                            "BH_lt_0.05_increasing", "BH_lt_0.05_decreasing"),
                   value = c(n_tax, length(ids4), B4, sum(res$q_holm_perm < 0.05), k, sum(prev$q_BH_perm < 0.05), cut,
                             sum(res$bh_decision_within_mc_error), sum(res$p_perm < 0.05), sum(res$p_perm < 0.01),
                             sum(res$q_BH_perm < 0.05 & res$lfc > 0), sum(res$q_BH_perm < 0.05 & res$lfc < 0)))
write.csv(summ, file.path(OUT, "ancombc2_age_permutation_summary_v2.csv"), row.names = FALSE)
print(summ)
write.csv(res[res$p_perm <= 0.02, c("taxon", "lfc_10d", "n_perm", "p_perm_before_fourth_pass", "p_perm", "q_holm_perm",
                                    "q_BH_perm", "bh_decision_within_mc_error")],
          file.path(OUT, "ancombc2_age_permutation_v2_top.csv"), row.names = FALSE)
cat("done\n")
