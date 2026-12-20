# Beta diversity with the raceway as the experimental unit, for four distance metrics.
#
# Overall test: swab-level PERMANOVA pseudo-F, with the null distribution built by permuting age labels
# across whole raceways (the raceway -> age mapping is shuffled; swabs never move between raceways).
# permute::how(plots = raceway) cannot do this because whole-plot permutation requires equal plot sizes
# (4-13 swabs per raceway here), so the pseudo-F is computed directly from the Gower-centred matrix.
#
# Also: adonis2 on raceway centroids (n = 17), Mantel (community distance vs age difference), exact
# pairwise tests by complete enumeration of raceway labellings, betadisper on centroids.
# Raceway "profiles" are centroids in the principal-coordinate space of each swab-level distance
# (Gower centroids). A pooled-profile version (rarefied counts summed per raceway) is also run;
# pooled presence/absence metrics scale with swab number (4-13 per raceway), which is why the
# centroid version is the main one.
# Writes the s1a_*.csv tables (Supplementary Tables S1-S8, S10 and S12).

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))

sd_r <- meta[sample_names(phy_wall_swabs_rarefy), ]
stopifnot(all(sapply(DISTS, function(d) identical(labels(d), rownames(sd_r)))))
rw_info <- data.frame(raceway_table, row.names = as.character(raceway_table$Raceway))

# ---------------------------------------------------------------------------
# Core pseudo-F machinery
# ---------------------------------------------------------------------------
gower <- function(Dm) {
  A <- -0.5 * Dm^2
  A <- sweep(A, 1, rowMeans(A)); sweep(A, 2, colMeans(A))
}

# Precompute raceway block sums of G for a set of swabs
prep_blocks <- function(D, swabs) {
  Dm <- as.matrix(D)[swabs, swabs]
  G <- gower(Dm)
  rw <- factor(as.character(sd_r[swabs, "Raceway"]))
  Z <- model.matrix(~ rw - 1); colnames(Z) <- levels(rw)
  list(Rm = t(Z) %*% G %*% Z, m = colSums(Z), SST = sum(diag(G)), n = length(swabs),
       raceways = levels(rw))
}

F_factor <- function(lab, B) {
  k <- length(unique(lab))
  SSB <- sum(vapply(split(seq_along(lab), lab), function(i) sum(B$Rm[i, i]) / sum(B$m[i]), 0))
  SSW <- B$SST - SSB
  c(F = (SSB / (k - 1)) / (SSW / (B$n - k)), R2 = SSB / B$SST)
}

F_cont <- function(a, B) {
  ac <- a - sum(B$m * a) / sum(B$m)
  SSB <- as.numeric(crossprod(ac, B$Rm %*% ac)) / sum(B$m * ac^2)
  SSW <- B$SST - SSB
  c(F = SSB / (SSW / (B$n - 2)), R2 = SSB / B$SST)
}

# All distinct orderings of a multiset (used for exact enumeration on small raceway sets)
multiset_perms <- function(x) {
  if (length(x) <= 1) return(list(x))
  out <- list()
  for (v in unique(x)) {
    rest <- x[-match(v, x)]
    for (p in multiset_perms(rest)) out[[length(out) + 1]] <- c(v, p)
  }
  out
}
n_multiset <- function(x) factorial(length(x)) / prod(factorial(table(x)))

# Restricted-permutation test: labels live on raceways
raceway_perm_test <- function(B, lab, stat_fun, nperm = PERMS, max_enum = 1e5, seed = SEED) {
  obs <- stat_fun(lab, B)
  if (n_multiset(lab) <= max_enum) {
    perms <- multiset_perms(lab)
    Fs <- vapply(perms, function(l) stat_fun(l, B)["F"], 0)
    p <- mean(Fs >= obs["F"] - 1e-10 * abs(obs["F"]))
    method <- sprintf("exact (%d labelings)", length(perms))
  } else {
    set.seed(seed)
    Fs <- vapply(seq_len(nperm), function(i) stat_fun(sample(lab), B)["F"], 0)
    p <- (1 + sum(Fs >= obs["F"] - 1e-10 * abs(obs["F"]))) / (nperm + 1)
    method <- sprintf("random (%d perms)", nperm)
  }
  data.frame(F = obs[["F"]], R2 = obs[["R2"]], p = p, method = method)
}

# Raceway centroid distances (Gower centroids): d2(r,s) = Gbar_rr + Gbar_ss - 2 Gbar_rs
centroid_dist <- function(B) {
  Gb <- B$Rm / outer(B$m, B$m)
  d2 <- outer(diag(Gb), diag(Gb), "+") - 2 * Gb
  n_neg <- sum(d2[upper.tri(d2)] < 0)
  d2[d2 < 0] <- 0
  structure(as.dist(sqrt(d2)), n_negative = n_neg)
}

# Sanity check: the block formula reproduces adonis2's swab-level pseudo-F
local({
  B <- prep_blocks(DISTS$Bray, rownames(sd_r))
  lab <- as.character(rw_info[B$raceways, "Age"])
  f_block <- F_factor(lab, B)[["F"]]
  f_adonis <- adonis2(DISTS$Bray ~ Age, data = sd_r, permutations = 0)$F[1]
  stopifnot(abs(f_block - f_adonis) < 1e-8)
  ac <- F_cont(rw_info[B$raceways, "Age_days"], B)[["F"]]
  stopifnot(abs(ac - adonis2(DISTS$Bray ~ Age_days, data = sd_r, permutations = 0)$F[1]) < 1e-8)
})

# ---------------------------------------------------------------------------
# Pooled-profile raceway distances (robustness variant)
# ---------------------------------------------------------------------------
pooled_dists <- function(rws) {
  pr <- subset_raceways(phy_wall_swabs_rarefy, rws)
  sample_data(pr)$RW <- as.character(sample_data(pr)$Raceway)
  pm <- merge_samples(pr, "RW", fun = sum)
  pc <- merge_samples(subset_raceways(phy_wall_swabs_clean, rws) %>%
                        { sample_data(.)$RW <- as.character(sample_data(.)$Raceway); . }, "RW", fun = sum)
  m <- as(otu_table(pm), "matrix"); if (taxa_are_rows(pm)) m <- t(m)
  clr <- pc %>% tax_transform("clr", rank = "unique") %>% otu_get() %>% as("matrix")
  if (!all(rws %in% rownames(clr))) clr <- t(clr)
  o <- sort(rws)
  out <- list(
    Bray      = vegdist(m[o, ] / rowSums(m[o, ]), "bray"),
    Jaccard   = vegdist(m[o, ], "jaccard", binary = TRUE),
    wUniFrac  = as.dist(as.matrix(UniFrac(pm, weighted = TRUE))[o, o]),
    uUniFrac  = as.dist(as.matrix(UniFrac(pm, weighted = FALSE))[o, o]),
    Aitchison = dist(clr[o, ])
  )
  out
}

# ---------------------------------------------------------------------------
# Run everything for one raceway subset
# ---------------------------------------------------------------------------
run_subset <- function(subset_name, rws) {
  swabs <- rownames(sd_r)[as.character(sd_r$Raceway) %in% rws]
  res_main <- list(); res_agg <- list(); res_pair <- list(); res_bd <- list(); cdists <- list()
  set.seed(SEED)
  pooled <- pooled_dists(rws)

  for (nm in names(DISTS)) {
    B <- prep_blocks(DISTS[[nm]], swabs)
    rwi <- rw_info[B$raceways, ]
    lab <- as.character(rwi$Age); ages_num <- rwi$Age_days

    # (i) restricted permutation, swab-level pseudo-F
    tf <- raceway_perm_test(B, lab, F_factor)
    tc <- raceway_perm_test(B, ages_num, F_cont)
    res_main[[nm]] <- bind_rows(
      data.frame(subset = subset_name, metric = nm, age_as = "factor", tf),
      data.frame(subset = subset_name, metric = nm, age_as = "continuous", tc))

    # (ii) adonis2 on raceway centroids and pooled profiles; Mantel
    Dc <- centroid_dist(B); cdists[[nm]] <- Dc
    for (agg in c("centroid", "pooled")) {
      Dx <- if (agg == "centroid") Dc else pooled[[nm]]
      Dx <- as.dist(as.matrix(Dx)[B$raceways, B$raceways])
      set.seed(SEED); a1 <- adonis2(Dx ~ Age, data = rwi, permutations = PERMS)
      set.seed(SEED); a2 <- adonis2(Dx ~ Age_days, data = rwi, permutations = PERMS)
      set.seed(SEED); mt_s <- mantel(Dx, dist(ages_num), method = "spearman", permutations = PERMS)
      set.seed(SEED); mt_p <- mantel(Dx, dist(ages_num), method = "pearson", permutations = PERMS)
      res_agg[[paste(nm, agg)]] <- data.frame(
        subset = subset_name, metric = nm, profile = agg, n_raceways = length(B$raceways),
        factor_R2 = a1$R2[1], factor_F = a1$F[1], factor_p = a1$`Pr(>F)`[1],
        cont_R2 = a2$R2[1], cont_F = a2$F[1], cont_p = a2$`Pr(>F)`[1],
        mantel_spearman_r = mt_s$statistic, mantel_spearman_p = mt_s$signif,
        mantel_pearson_r = mt_p$statistic, mantel_pearson_p = mt_p$signif,
        centroid_negative_d2 = if (agg == "centroid") attr(Dc, "n_negative") else NA)
    }

    # (iii) pairwise, exact enumeration over raceway labelings
    ages_present <- AGES[AGES %in% lab]
    prs <- combn(ages_present, 2)
    pw <- lapply(seq_len(ncol(prs)), function(j) {
      a <- prs[1, j]; b <- prs[2, j]
      sw <- swabs[as.character(sd_r[swabs, "Age"]) %in% c(a, b)]
      Bp <- prep_blocks(DISTS[[nm]], sw)
      lp <- as.character(rw_info[Bp$raceways, "Age"])
      t <- raceway_perm_test(Bp, lp, F_factor, max_enum = Inf)
      na <- sum(lp == a); nb <- sum(lp == b)
      data.frame(subset = subset_name, metric = nm, pair = paste(a, "vs", b),
                 raceways_a = na, raceways_b = nb, swabs = length(sw),
                 F_swab = t$F, R2_swab = t$R2, p_exact = t$p,
                 min_possible_p = ifelse(na == nb, 2, 1) / choose(na + nb, na))
    })
    pw <- bind_rows(pw)
    pw$p_holm <- p.adjust(pw$p_exact, "holm")
    pw$min_possible_p_holm <- pmin(1, pw$min_possible_p * nrow(pw))
    res_pair[[nm]] <- pw

    # (iv) betadisper on raceway centroids (bias-adjusted for small groups)
    bd <- betadisper(Dc, rwi$Age, bias.adjust = TRUE)
    set.seed(SEED); pt <- permutest(bd, permutations = PERMS)
    z <- bd$distances; early <- rwi$Stage == "Early"
    d_obs <- mean(z[early]) - mean(z[!early])
    set.seed(SEED)
    d_perm <- replicate(PERMS, { s <- sample(early); mean(z[s]) - mean(z[!s]) })
    p_el <- (1 + sum(abs(d_perm) >= abs(d_obs) - 1e-12)) / (PERMS + 1)
    bds <- betadisper(Dc, rwi$Stage, bias.adjust = TRUE)
    set.seed(SEED); pts <- permutest(bds, permutations = PERMS)
    grp <- tapply(z, rwi$Age, mean)
    res_bd[[nm]] <- data.frame(
      subset = subset_name, metric = nm,
      omnibus_age_F = pt$tab$F[1], omnibus_age_p = pt$tab$`Pr(>F)`[1],
      mean_dist_early_ages = mean(z[early]), mean_dist_late_ages = mean(z[!early]),
      early_minus_late = d_obs, early_vs_late_perm_p = p_el,
      stage_grouping_dist_early = bds$group.distances["Early"],
      stage_grouping_dist_late = bds$group.distances["Late"],
      stage_grouping_p = pts$tab$`Pr(>F)`[1],
      t(setNames(grp[AGES[AGES %in% names(grp)]], paste0("dist_day", AGES[AGES %in% names(grp)]))),
      check.names = FALSE)
  }
  list(main = bind_rows(res_main), agg = bind_rows(res_agg), pair = bind_rows(res_pair),
       bd = bind_rows(res_bd), cdists = cdists)
}

results <- lapply(names(SUBSETS), function(s) run_subset(s, SUBSETS[[s]]))
names(results) <- names(SUBSETS)

out_csv(bind_rows(lapply(results, `[[`, "main")), "s1a_permanova_restricted_raceway_perm.csv")
out_csv(bind_rows(lapply(results, `[[`, "agg")), "s1a_permanova_raceway_aggregated_adonis2_mantel.csv")
out_csv(bind_rows(lapply(results, `[[`, "pair")), "s1a_permanova_pairwise_raceway_exact.csv")
out_csv(bind_rows(lapply(results, `[[`, "bd")), "s1a_betadisper_raceway_centroids.csv")
saveRDS(results$all$cdists, file.path(CACHE, "raceway_centroid_dists.rds"))

# Swab-level dispersion by age, for reference (not used in the paper)
swab_bd <- bind_rows(lapply(names(DISTS), function(nm) {
  bd <- betadisper(DISTS[[nm]], sd_r$Age)
  z <- bd$distances; early <- sd_r$Stage == "Early"
  data.frame(metric = nm, swab_mean_dist_early_ages = mean(z[early]),
             swab_mean_dist_late_ages = mean(z[!early]),
             t(setNames(tapply(z, sd_r$Age, mean), paste0("swab_dist_day", AGES))), check.names = FALSE)
}))
out_csv(swab_bd, "s1a_betadisper_swab_level_reference.csv")

# ---------------------------------------------------------------------------
# Variance partitioning on raceway centroids: age (continuous days), disease, treatment (not used in the paper).
# Age is continuous here because, with age as a 6-level factor, disease (State) is an exact
# function of age (days 38 and 53 = Diseased, all others Healthy) and its unique fraction is 0.
# ---------------------------------------------------------------------------
rwi_all <- rw_info[RW_ALL, ]
vp_rows <- list(); vp_tests <- list()
for (nm in names(DISTS)) {
  Dc <- as.dist(as.matrix(results$all$cdists[[nm]])[RW_ALL, RW_ALL])
  vp <- varpart(Dc, ~ Age_days, ~ Disease, ~ Treated, data = rwi_all)
  ind <- vp$part$indfract
  vp_rows[[nm]] <- data.frame(metric = nm, fraction = rownames(ind), adj_R2 = ind$Adj.R.square,
                              testable = ind$Testable, row.names = NULL)
  fr <- vp$part$fract
  vp_rows[[paste(nm, "marg")]] <- data.frame(metric = nm, fraction = paste("marginal", rownames(fr)),
                                             adj_R2 = fr$Adj.R.square, testable = fr$Testable, row.names = NULL)
  set.seed(SEED)
  u_age <- anova(dbrda(Dc ~ Age_days + Condition(Disease + Treated), data = rwi_all), permutations = PERMS)
  set.seed(SEED)
  u_dis <- anova(dbrda(Dc ~ Disease + Condition(Age_days + Treated), data = rwi_all), permutations = PERMS)
  set.seed(SEED)
  u_trt <- anova(dbrda(Dc ~ Treated + Condition(Age_days + Disease), data = rwi_all), permutations = PERMS)
  vp_tests[[nm]] <- data.frame(metric = nm,
                               unique_age_F = u_age$F[1], unique_age_p = u_age$`Pr(>F)`[1],
                               unique_disease_F = u_dis$F[1], unique_disease_p = u_dis$`Pr(>F)`[1],
                               unique_treated_F = u_trt$F[1], unique_treated_p = u_trt$`Pr(>F)`[1])
}
out_csv(bind_rows(vp_rows), "s1f_varpart_raceway_centroids.csv")
out_csv(bind_rows(vp_tests), "s1f_varpart_unique_fraction_tests.csv")
