# Genus lineages, genus means by raceway and the day 9 share of the early taxa (numbers quoted in the text).
#   1. Lineage (Phylum to Family) of each of the 280 genus-level taxa in the ANCOM-BC2 models
#      (genus_lineages_280.csv).
#   2. Raceway mean relative abundance of every one of those taxa (percentage of each swab's reads, ASVs
#      pooled by the Genus column as in the model, then the mean over swabs in a raceway;
#      genus_raceway_means_280.csv).
#   3. Day 9 share of Comamonadaceae (family) + Flavobacterium + Rheinheimera, per swab and per raceway
#      (day9_founder_share.csv).
suppressPackageStartupMessages({ library(phyloseq); library(tidyverse) })
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL
ps <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))$ws_clean
sd <- data.frame(sample_data(ps)); sd$Raceway <- as.character(sd$Raceway)
sd$Age <- as.numeric(as.character(sd$Maturity_Days))
tt <- as.data.frame(as(tax_table(ps), "matrix"))
otu <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) otu <- t(otu)
otu <- otu[, rownames(sd)]
stopifnot(nsamples(ps) == 123, n_distinct(sd$Raceway) == 17)
a <- read.csv(file.path(OUT, "ancombc2_age_permutation_genus.csv"))
m <- rowsum(otu, tt$Genus); m <- m[rowMeans(m > 0) >= 0.10, ]
stopifnot(setequal(rownames(m), a$taxon))
lin <- tt %>% filter(Genus %in% a$taxon) %>% group_by(Genus) %>%
  summarise(across(c(Phylum, Class, Order, Family), ~ paste(sort(unique(.x)), collapse = " | ")), n_asv = n(), .groups = "drop")
write.csv(lin, file.path(OUT, "genus_lineages_280.csv"), row.names = FALSE)
ra <- sweep(m, 2, colSums(otu), "/") * 100
rw <- as.data.frame(t(ra), check.names = FALSE) %>% mutate(Raceway = sd$Raceway, Age = sd$Age) %>%
  pivot_longer(-c(Raceway, Age), names_to = "taxon", values_to = "pct") %>%
  group_by(taxon, Raceway, Age) %>% summarise(mean_pct = mean(pct), n_swabs = n(), .groups = "drop") %>%
  arrange(taxon, Age, Raceway)
stopifnot(nrow(rw) == 280 * 17)
write.csv(rw, file.path(OUT, "genus_raceway_means_280.csv"), row.names = FALSE)
grp <- (tt$Family == "Comamonadaceae" | tt$Genus %in% c("Flavobacterium", "Rheinheimera"))
grp[is.na(grp)] <- FALSE
share <- colSums(otu[grp, ]) / colSums(otu) * 100
d9 <- data.frame(sample = rownames(sd), Raceway = sd$Raceway, Age = sd$Age, share = share) %>% filter(Age == 9)
res <- bind_rows(d9 %>% group_by(Raceway) %>% summarise(level = "raceway mean", n = n(), value = mean(share), min = min(share), max = max(share)),
                 d9 %>% summarise(Raceway = "all day 9 swabs", level = "swab median", n = n(), value = median(share), min = min(share), max = max(share)))
write.csv(res, file.path(OUT, "day9_founder_share.csv"), row.names = FALSE)
print(as.data.frame(res))
cat("done\n")
