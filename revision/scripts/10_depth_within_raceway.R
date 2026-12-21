# Depth below the waterline and raceway within age (Supplementary Table S11). Depth varies within a
# raceway, so depth labels are permuted among swabs of the same raceway (permute::how(blocks = Raceway));
# raceway within age is tested with permutations within age. Uses the reanalysis objects (same rarefied
# table and microViz UniFrac as the other analyses).
# Writes depth_permanova_within_raceway.csv and depth_by_raceway_counts.csv.

suppressPackageStartupMessages({ library(phyloseq); library(tidyverse); library(vegan); library(permute) })

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
SEED <- 123; PERMS <- 9999

objs  <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))
DISTS <- readRDS(file.path(REAN, "cache", "swab_distances.rds"))
meta  <- data.frame(sample_data(objs$ws_rare))
meta$Raceway <- factor(as.character(meta$Raceway))
meta$Age <- factor(as.character(meta$Maturity_Days), levels = c("9", "23", "38", "53", "65", "80"))

dl <- c("Air-Water Interface", "1 Swab Length", "2 Swab Lengths", "3 Swab Lengths", "Base of Wall")
dv <- trimws(as.character(meta$Depth))
keep <- !is.na(dv) & dv != ""
md <- meta[keep, ]
md$Depth <- factor(trimws(as.character(md$Depth)), levels = dl)
stopifnot(!any(is.na(md$Depth)))

sub_dist <- function(D, ids) as.dist(as.matrix(D)[ids, ids])

rows <- list()
for (nm in names(DISTS)) {
  D <- sub_dist(DISTS[[nm]], rownames(md))
  within_rw <- how(blocks = md$Raceway, nperm = PERMS)
  within_age <- how(blocks = md$Age, nperm = PERMS)

  set.seed(SEED); m_free  <- adonis2(D ~ Depth, data = md, permutations = PERMS, by = "terms")
  set.seed(SEED); m_blk   <- adonis2(D ~ Depth, data = md, permutations = within_rw, by = "terms")
  set.seed(SEED); m_rwdep <- adonis2(D ~ Raceway + Depth, data = md, permutations = within_rw, by = "terms")
  set.seed(SEED); m_agerw <- adonis2(D ~ Age + Raceway, data = md, permutations = within_age, by = "terms")

  bd <- betadisper(D, md$Depth)
  set.seed(SEED); bd_free <- permutest(bd, permutations = PERMS)
  set.seed(SEED); bd_blk  <- permutest(bd, permutations = within_rw)

  rows[[nm]] <- data.frame(
    metric = nm, n_swabs = nrow(md), n_raceways = nlevels(droplevels(md$Raceway)),
    depth_R2 = m_free["Depth", "R2"], depth_F = m_free["Depth", "F"],
    depth_p_free = m_free["Depth", "Pr(>F)"], depth_p_within_raceway = m_blk["Depth", "Pr(>F)"],
    depth_after_raceway_R2 = m_rwdep["Depth", "R2"], depth_after_raceway_F = m_rwdep["Depth", "F"],
    depth_after_raceway_p_within_raceway = m_rwdep["Depth", "Pr(>F)"],
    raceway_R2_alone_with_depth = m_rwdep["Raceway", "R2"],
    age_R2 = m_agerw["Age", "R2"], raceway_within_age_R2 = m_agerw["Raceway", "R2"],
    raceway_within_age_p_within_age = m_agerw["Raceway", "Pr(>F)"],
    dispersion_F = bd_free$tab["Groups", "F"], dispersion_p_free = bd_free$tab["Groups", "Pr(>F)"],
    dispersion_p_within_raceway = bd_blk$tab["Groups", "Pr(>F)"])
}
res <- bind_rows(rows)
write.csv(res, file.path(OUT, "depth_permanova_within_raceway.csv"), row.names = FALSE)

# Depth levels per raceway (how balanced the within-raceway design is)
tab <- as.data.frame.matrix(table(md$Raceway, md$Depth))
tab$Raceway <- rownames(tab)
write.csv(tab, file.path(OUT, "depth_by_raceway_counts.csv"), row.names = FALSE)

cat("done\n")
