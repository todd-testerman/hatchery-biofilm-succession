# How many of the ASVs found at only one biofilm age come from a single raceway? (quoted in the text)
# Rarefied wall-swab table (8,000 reads per swab), presence per swab. An ASV is unique to an age if it is
# present in at least one swab of that age and in no swab of any other age. For each such ASV, count the
# raceways of that age in which it is present. Writes unique_asv_by_raceway.csv.
# This is a per-swab presence analysis, not the Figure 4 merge-then-rarefy procedure, so the counts of
# unique ASVs differ from Figure 4; the question here is only how they are spread over raceways.

suppressPackageStartupMessages({ library(phyloseq); library(tidyverse) })
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL

ps <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))$ws_rare
sd <- data.frame(sample_data(ps))
otu <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) otu <- t(otu)
otu <- otu[, rownames(sd)]
age <- as.numeric(as.character(sd$Maturity_Days)); rw <- as.character(sd$Raceway)
stopifnot(ncol(otu) == 123, length(unique(rw)) == 17, all(colSums(otu) == 8000))
pres <- otu > 0
pres <- pres[rowSums(pres) > 0, ]

ages <- sort(unique(age))
by_age <- sapply(ages, function(a) rowSums(pres[, age == a, drop = FALSE]) > 0)
colnames(by_age) <- ages
n_ages <- rowSums(by_age)
res <- bind_rows(lapply(ages, function(a) {
  u <- names(which(by_age[, as.character(a)] & n_ages == 1))
  rws <- unique(rw[age == a])
  n_rw <- sapply(u, function(x) sum(sapply(rws, function(r) any(pres[x, rw == r & age == a]))))
  n_sw <- rowSums(pres[u, age == a, drop = FALSE])
  data.frame(age = a, raceways_at_age = length(rws), swabs_at_age = sum(age == a), unique_asvs = length(u),
             in_one_raceway = sum(n_rw == 1), pct_in_one_raceway = 100 * mean(n_rw == 1),
             in_one_swab = sum(n_sw == 1), pct_in_one_swab = 100 * mean(n_sw == 1))
}))
write.csv(res, file.path(OUT, "unique_asv_by_raceway.csv"), row.names = FALSE)
print(res, digits = 3)
cat("range of pct_in_one_raceway:", round(range(res$pct_in_one_raceway), 1), "\n")
cat("done\n")
