# Sphingomonadaceae and Saprospiraceae relative abundance by raceway (values quoted in the text).
# Percentage of each swab's total reads (ws_clean), ASVs pooled by the Family column, then the mean over
# the swabs of each raceway. Writes sphingomonadaceae_saprospiraceae_raceway_means.csv.

suppressPackageStartupMessages({ library(phyloseq); library(tidyverse) })

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL
FAMS <- c("Sphingomonadaceae", "Saprospiraceae")

ps <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))$ws_clean
sd <- data.frame(sample_data(ps))
sd$Raceway <- as.character(sd$Raceway)
sd$Age <- as.numeric(as.character(sd$Maturity_Days))
tt <- as.data.frame(as(tax_table(ps), "matrix"))
otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu <- t(otu)
otu <- otu[, rownames(sd)]
stopifnot(nsamples(ps) == 123, all(FAMS %in% tt$Family))

keep <- tt$Family %in% FAMS
ra <- sweep(rowsum(otu[keep, ], tt$Family[keep]), 2, colSums(otu), "/") * 100

rw <- as.data.frame(t(ra)) %>%
  mutate(Raceway = sd$Raceway, Age = sd$Age) %>%
  pivot_longer(all_of(FAMS), names_to = "taxon", values_to = "pct") %>%
  group_by(taxon, Raceway, Age) %>%
  summarise(mean_pct = mean(pct), n_swabs = n(), .groups = "drop") %>%
  arrange(taxon, Age, Raceway)
stopifnot(n_distinct(rw$Raceway) == 17)

write.csv(rw, file.path(OUT, "sphingomonadaceae_saprospiraceae_raceway_means.csv"), row.names = FALSE)
cat("Day 38 raceway means (%):\n")
print(rw %>% filter(Age == 38) %>% select(taxon, Raceway, mean_pct, n_swabs) %>%
        mutate(mean_pct = round(mean_pct, 1)) %>% as.data.frame())
