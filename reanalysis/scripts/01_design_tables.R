# Design tables, qPCR medians by age and the feature table for the random forest regression.
#   s0_design_table_raceways.csv  one row per raceway: age, swabs, disease and treatment history
#   s0_design_table_by_age.csv    raceways and swabs at each age (Supplementary Tables S5-S8)
#   s0_qpcr_medians_by_age.csv    median 16S rRNA gene copies per swab at each age (Results)
#   cache/rf_data.rds             ASV table for the random forest regression (05b and revision script 52)

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "00_setup.R"))

# ---------------------------------------------------------------------------
# Design tables
# ---------------------------------------------------------------------------
detail_cols <- c("Raceway", "Maturity_Days_Exact", "State", "Diseases_Past", "Diseases_Current",
                 "Diseases_Future", "Salt", "Hydrogen_Peroxide", "ChloramineT", "Splash",
                 "Raceway_Notes", "Percent_Mortality_SamplingDay", "Percent_Mortality_2Weeks")
detail <- meta[, detail_cols] %>% distinct(Raceway, .keep_all = TRUE)
design <- raceway_table %>%
  left_join(detail, by = "Raceway") %>%
  left_join(meta %>% group_by(Raceway) %>%
              summarise(n_qpcr = sum(!is.na(X16S_Copies)),
                        sample_dates = paste(sort(unique(substr(SampleID, 3, 10))), collapse = ";"),
                        .groups = "drop"), by = "Raceway")
out_csv(design, "s0_design_table_raceways.csv")

by_age <- raceway_table %>%
  group_by(Age) %>%
  summarise(swabs_per_raceway = paste(paste0(Raceway, "=", n_swabs), collapse = "; "),
            n_raceways = n(), n_swabs = sum(n_swabs),
            n_diseased = sum(Disease == "Diseased"), n_treated = sum(Treated == "Treated"),
            .groups = "drop") %>%
  mutate(flag = case_when(n_raceways == 1 ~ "ONLY ONE RACEWAY",
                          n_raceways == 2 ~ "only two raceways",
                          TRUE ~ ""))
out_csv(by_age, "s0_design_table_by_age.csv")

# ---------------------------------------------------------------------------
# qPCR: median 16S rRNA gene copies per swab at each age (the tests are in 03_alpha_qpcr.R)
# ---------------------------------------------------------------------------
sd_ws <- meta[sample_names(phy_wall_swabs_clean), ]
sd_ws$Copies_16S <- as.numeric(as.character(sd_ws$X16S_Copies))
meds_age <- tapply(sd_ws$Copies_16S, sd_ws$Age, median, na.rm = TRUE)
out_csv(data.frame(Age = names(meds_age), median_16S_copies = as.numeric(meds_age),
                   n_swabs = as.integer(table(sd_ws$Age)[names(meds_age)]),
                   n_missing = as.integer(tapply(is.na(sd_ws$Copies_16S), sd_ws$Age, sum)[names(meds_age)])),
        "s0_qpcr_medians_by_age.csv")

# ---------------------------------------------------------------------------
# Feature table for the random forest: ASVs in at least 10% of swabs, more than one read in total.
# Column 1 (response) is an early/late label that is not used; the regression scripts drop it and use age in days.
# ---------------------------------------------------------------------------
ps_rf <- tax_filter(phy_wall_swabs_clean, min_prevalence = 1/10, verbose = FALSE)
ps_rf <- filter_taxa(ps_rf, function(x) sum(x) > 1, prune = TRUE)
taxa_names(ps_rf) <- paste0("ASV", taxa_names(ps_rf))
predictors <- t(as(phyloseq::otu_table(ps_rf), "matrix"))
response <- as.factor(phyloseq::sample_data(ps_rf)$Maturity_Group)
rf.data <- data.frame(response, predictors, check.names = TRUE)
rf_meta <- meta[sample_names(ps_rf), ]
saveRDS(list(rf.data = rf.data, rf_meta = rf_meta, tax = data.frame(phyloseq::tax_table(ps_rf)@.Data)),
        file.path(CACHE, "rf_data.rds"))
cat("done\n")
