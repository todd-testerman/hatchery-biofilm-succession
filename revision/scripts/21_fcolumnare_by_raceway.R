# Relative abundance of Flavobacterium columnare by raceway, with disease status (quoted in the Results).
# Percentage of each swab's total reads, then mean, median and maximum over the swabs of a raceway.
# Writes fcolumnare_by_raceway.csv.

suppressPackageStartupMessages({ library(phyloseq); library(tidyverse) })

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL

ps <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))$ws_clean
sd <- data.frame(sample_data(ps))
sd$Raceway <- as.character(sd$Raceway)
sd$Age <- as.numeric(as.character(sd$Maturity_Days))
design <- read.csv(file.path(REAN, "s0_design_table_raceways.csv"))
tt <- as.data.frame(as(tax_table(ps), "matrix"))
otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu <- t(otu)
otu <- otu[, rownames(sd)]
stopifnot(nsamples(ps) == 123, n_distinct(sd$Raceway) == 17)

# --- F. columnare by raceway ---
sp <- paste(tt$Genus, tt$Species)
fc_rows <- grepl("columnare", sp)
stopifnot(any(fc_rows))
fc <- data.frame(Raceway = sd$Raceway, Age = sd$Age,
                 pct = colSums(otu[fc_rows, , drop = FALSE]) / colSums(otu) * 100) %>%
  group_by(Age, Raceway) %>%
  summarise(mean_pct = mean(pct), median_pct = median(pct), max_pct = max(pct),
            swabs_detected = sum(pct > 0), n_swabs = n(), .groups = "drop") %>%
  left_join(design %>% select(Raceway, State, Diseases_Current, Diseases_Past), by = "Raceway") %>%
  arrange(Age, Raceway)
write.csv(fc, file.path(OUT, "fcolumnare_by_raceway.csv"), row.names = FALSE)

print(as.data.frame(fc), digits = 3)
cat("done\n")
