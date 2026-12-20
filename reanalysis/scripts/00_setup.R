# Shared setup, sourced by every reanalysis script. Builds the 123 wall-swab phyloseq objects from the
# QIIME 2 artifacts and mapping_file_all_runs.txt (same subset, taxonomy fixes and filters as
# Updated_2021_markdown_for_pub.Rmd), the 8,000-read rarefied table and the swab-level distance
# matrices, and caches them in reanalysis/cache/ (phyloseq_objects.rds, swab_distances.rds).

suppressPackageStartupMessages({
  library(phyloseq); library(qiime2R); library(tidyverse); library(microViz)
  library(vegan); library(microbiome)
})

# --- Paths (resolved from the calling script's location) ---
.args <- commandArgs(trailingOnly = FALSE)
.script <- sub("^--file=", "", .args[grep("^--file=", .args)])
REAN  <- normalizePath(file.path(dirname(.script), ".."), winslash = "/")
PROJ  <- normalizePath(file.path(REAN, ".."), winslash = "/")
CACHE <- file.path(REAN, "cache")
dir.create(CACHE, showWarnings = FALSE)
out_csv <- function(df, name) write.csv(df, file.path(REAN, name), row.names = FALSE)

SEED  <- 123
PERMS <- 9999
AGES  <- c("9", "23", "38", "53", "65", "80")

build_objects <- function() {
  old <- setwd(PROJ); on.exit(setwd(old))
  phy <- qza_to_phyloseq(
    features = "table-all-runs.qza",
    tree     = "phylogeny/rooted_tree.qza",
    taxonomy = "taxonomy-sv-all-runs.qza",
    metadata = "mapping_file_all_runs.txt"
  )
  phy <- phy %>%
    tax_fix(
      min_length = 3,
      unknowns = c("", "Incertae_Sedis", "uncultured", "Unknown_Family", "Unknown_Family Family"),
      sep = " ", anon_unique = TRUE, suffix_rank = "classified"
    )
  phy@tax_table <- gsub("d__", "", phy@tax_table)
  phy@sam_data$Maturity_Days <- factor(phy@sam_data$Maturity_Days, levels = AGES)

  ws <- subset_samples(phy, State != "Dry" & Time_Series != "Yes")
  ws <- subset_samples(ws, Sample_Type == "Wall")
  ws <- subset_samples(ws, Material == "Concrete")

  # The Rmd calls set.seed(123) when its packages load, and rarefy_even_depth(phy_wall_swabs, 8000)
  # is its first random draw, so seeding immediately before reproduces that draw.
  set.seed(SEED)
  ws_rare <- rarefy_even_depth(ws, 8000, verbose = FALSE)

  ws_filter <- tax_filter(ws, min_prevalence = 2, verbose = FALSE)
  ws_clean  <- filter_taxa(ws_filter, function(x) sum(x) > 1, prune = TRUE)

  list(ws = ws, ws_rare = ws_rare, ws_clean = ws_clean)
}

cache_file <- file.path(CACHE, "phyloseq_objects.rds")
if (!file.exists(cache_file)) saveRDS(build_objects(), cache_file)
objs <- readRDS(cache_file)
phy_wall_swabs        <- objs$ws
phy_wall_swabs_rarefy <- objs$ws_rare
phy_wall_swabs_clean  <- objs$ws_clean

# --- Design variables (per raceway, taken directly from the mapping file) ---
# Disease  = the mapping file's State column (Healthy / Diseased).
# Treated  = any of Salt, Hydrogen_Peroxide, ChloramineT == "Yes" (the three chemical
#            treatments). Splash is not counted as a treatment.
add_design <- function(sd) {
  sd <- data.frame(sd)
  sd$SampleID  <- rownames(sd)
  sd$Raceway   <- factor(as.character(sd$Raceway))
  sd$Age       <- factor(as.character(sd$Maturity_Days), levels = AGES)
  sd$Age_days  <- as.numeric(as.character(sd$Maturity_Days))
  sd$Stage     <- factor(ifelse(sd$Age_days <= 38, "Early", "Late"), levels = c("Early", "Late"))
  sd$Disease   <- factor(sd$State, levels = c("Healthy", "Diseased"))
  sd$Treated   <- factor(ifelse(sd$Salt == "Yes" | sd$Hydrogen_Peroxide == "Yes" |
                                sd$ChloramineT == "Yes", "Treated", "Untreated"),
                         levels = c("Untreated", "Treated"))
  stopifnot(all(sd$Stage == sd$Maturity_Group))
  sd
}
meta <- add_design(sample_data(phy_wall_swabs))

raceway_table <- meta %>%
  group_by(Raceway) %>%
  summarise(Age = first(Age), Age_days = first(Age_days), Stage = first(Stage),
            Disease = first(Disease), Treated = first(Treated),
            n_swabs = n(), .groups = "drop") %>%
  arrange(Age_days, Raceway)

# Raceway subsets for the sensitivity analyses
RW_ALL        <- as.character(raceway_table$Raceway)
RW_NO_D53     <- as.character(raceway_table$Raceway[raceway_table$Age != "53"])
RW_UNTREATED  <- as.character(raceway_table$Raceway[raceway_table$Treated == "Untreated"])
SUBSETS <- list(all = RW_ALL, no_day53 = RW_NO_D53, untreated_only = RW_UNTREATED)

subset_raceways <- function(ps, rws) {
  keep <- as.character(sample_data(ps)$Raceway) %in% rws
  ps2 <- prune_samples(keep, ps)
  prune_taxa(taxa_sums(ps2) > 0, ps2)
}

# --- Distances (swab level), as in the Rmd ---
# Bray, Jaccard (binary), weighted and unweighted UniFrac on the 8,000-read rarefied table
# (UniFrac via microViz::dist_calc, i.e. GUniFrac, exactly as in the Rmd; phyloseq::UniFrac
# gives different values on this tree);
# Aitchison = Euclidean on CLR of the unrarefied, prevalence-filtered ("clean") table,
# microViz default zero replacement (halfmin).
swab_distances <- function(ps_rare, ps_clean) {
  m <- t(as(otu_table(ps_rare), "matrix"))
  clr <- ps_clean %>% tax_transform("clr", rank = "unique") %>% otu_get()
  clr <- as(clr, "matrix")
  if (!all(sample_names(ps_rare) %in% rownames(clr))) clr <- t(clr)
  list(
    Bray      = vegdist(m, "bray"),
    Jaccard   = vegdist(m, "jaccard", binary = TRUE),
    wUniFrac  = dist_get(dist_calc(ps_rare, dist = "wunifrac")),
    uUniFrac  = dist_get(dist_calc(ps_rare, dist = "unifrac")),
    Aitchison = dist(clr[sample_names(ps_rare), ])
  )
}

dist_file <- file.path(CACHE, "swab_distances.rds")
if (!file.exists(dist_file)) {
  set.seed(SEED)
  saveRDS(swab_distances(phy_wall_swabs_rarefy, phy_wall_swabs_clean), dist_file)
}
DISTS <- readRDS(dist_file)
