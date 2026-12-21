# Supplementary Figure 6: top 25 ASVs by importance in the random forest regression on biofilm age,
# fitted to all 123 swabs. Reads outputs/rf_regression_full_data_top25.csv from 52_rf_regression_perm.R, so the
# figure can be redrawn without rerunning the permutation test. Taxon names follow Figure 5
# ("Unclassified <family>" for ASVs not assigned to a genus); genus names are italic.

suppressPackageStartupMessages({ library(tidyverse); library(microViz); library(ggtext) })
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL

pretty_name <- function(x) {
  x <- gsub("_", " ", x)
  bin <- grepl(" (Kingdom|Phylum|Class|Order|Family)$", x)
  ifelse(bin, paste("Unclassified", sub(" (Kingdom|Phylum|Class|Order|Family)$", "", x)), x)
}
ital <- function(x) ifelse(grepl("^[A-Z][a-z]+$", x), paste0("*", x, "*"), x)

imp25 <- read.csv(file.path(OUT, "rf_regression_full_data_top25.csv"))
stopifnot(nrow(imp25) == 25, all(diff(imp25$IncNodePurity) <= 0))
imp25 <- imp25 %>% mutate(feature = factor(feature, levels = feature), taxon = pretty_name(Genus),
                          taxon = factor(taxon, levels = unique(taxon)))
set.seed(123)
pal <- distinct_palette(n = nlevels(imp25$taxon), add = NA); names(pal) <- levels(imp25$taxon)
p <- ggplot(imp25, aes(x = feature, y = IncNodePurity, fill = taxon)) +
  geom_col() +
  scale_fill_manual(values = pal, labels = ital) +
  labs(x = "ASV", y = "Importance (increase in node purity)", fill = NULL) +
  guides(fill = guide_legend(ncol = 3)) + theme_bw() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(), legend.position = "bottom",
        legend.text = element_markdown(size = 8), legend.key.size = unit(0.4, "cm"))
ggsave(file.path(FIG, "SFigure_6_RF_regression_25_asvs.png"), p, width = 8, height = 6, dpi = 300)
ggsave(file.path(FIG, "SFigure_6_RF_regression_25_asvs.tiff"), p, width = 8, height = 6, dpi = 300, compression = "lzw")
cat("legend:", levels(imp25$taxon), sep = "\n  ")
