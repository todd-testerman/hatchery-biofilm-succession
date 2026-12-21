# Figures 1 and 4 with genus names in italics, drawn with the Rmd's plotting code from the reanalysis
# objects (identical to the Rmd's phyloseq objects). Figure 4 is rarefied with a fixed seed so the draw is
# reproducible, and the counts quoted in the text are written from that same draw (figure4_seed123_counts.csv).
# Only single-word genus names are italicized; "X Family", "Bacteria Kingdom", "Other" and
# names with digits or punctuation stay roman, as do the SILVA labels Chloroplast and Mitochondria.

suppressPackageStartupMessages({
  library(phyloseq); library(tidyverse); library(microViz); library(patchwork)
  library(ComplexUpset); library(MicrobiotaProcess); library(ggtext)
})

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL
AGES <- c("9", "23", "38", "53", "65", "80")
SEED <- 123

objs <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))
phy_wall_swabs <- objs$ws
phy_wall_swabs_clean <- objs$ws_clean

ital <- function(x) ifelse(grepl("^[A-Z][a-z]+$", x) & !x %in% c("Other", "Chloroplast", "Mitochondria"), paste0("*", x, "*"), x)

# --- Palettes and themes, as in the Rmd ---
genus_palette <- distinct_palette(n = 41)
names(genus_palette) <- tax_top(phy_wall_swabs, n = 41, by = sum, rank = "Genus")
names(genus_palette)[42] <- "Other"
class_palette <- distinct_palette(n = 41)
names(class_palette) <- tax_top(phy_wall_swabs, n = 41, by = sum, rank = "Class")
names(class_palette)[42] <- "Other"

theme_barplot <- theme(
  axis.text.x = element_blank(),
  axis.ticks.x = element_blank(),
  strip.text.x = element_text(size = 8, face = "bold"),
  axis.text.y = element_text(size = 8, face = "bold"),
  axis.title.y = element_text(size = 12, face = "bold"),
  legend.key.size = unit(0.2, "cm")
)
theme_fig1_legend <- theme(
  legend.key.size = unit(0.42, "cm"),
  legend.text  = element_text(size = 9.5),
  legend.title = element_text(size = 13, face = "bold")
)

# --- Figure 1 (landscape layout) ---
barplot_ws_class <- comp_barplot(
  phy_wall_swabs, tax_level = "Class", n_taxa = 20,
  bar_outline_colour = "black", sample_order = "bray", palette = class_palette
) +
  facet_grid(cols = vars(Maturity_Days), scales = "free", space = "free") +
  theme_barplot + theme_fig1_legend

barplot_ws_genus <- comp_barplot(
  phy_wall_swabs, tax_level = "Genus", n_taxa = 30,
  bar_outline_colour = "black", sample_order = "bray", palette = genus_palette
) +
  facet_grid(cols = vars(Maturity_Days), scales = "free", space = "free") +
  theme_barplot + theme_fig1_legend +
  theme(legend.text = element_markdown(size = 9.5))
fill_scale <- barplot_ws_genus$scales$get_scales("fill")
fill_scale$labels <- ital

Figure_1_landscape <-
  (barplot_ws_class +
     guides(fill = guide_legend(ncol = 2, reverse = FALSE, title = "Class"))) /
  (barplot_ws_genus +
     guides(fill = guide_legend(ncol = 2, reverse = FALSE, title = "Genus"))) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(FIG, "Figure_1_barplots_landscape_italic.png"), Figure_1_landscape, width = 14, height = 9, dpi = 300)
ggsave(file.path(FIG, "Figure_1_barplots_landscape_italic.tiff"), Figure_1_landscape, width = 14, height = 9, dpi = 300, compression = "lzw")

# --- Figure 4 (UpSet, genus colouring), fixed rarefaction seed ---
phy_wall_swabs_clean_merged <- merge_samples(phy_wall_swabs_clean, group = "Maturity_Days")
sample_data(phy_wall_swabs_clean_merged)$Maturity_Days <- sample_names(phy_wall_swabs_clean_merged)
phy_wall_swabs_clean_merged_rarefy <- rarefy_even_depth(phy_wall_swabs_clean_merged, rngseed = SEED,
                                                        trimOTUs = TRUE, verbose = FALSE)

upset_wall_swabs <- get_upset(phy_wall_swabs_clean_merged_rarefy, factorNames = "Maturity_Days")
wall_swab_taxonomy <- as.data.frame(phy_wall_swabs_clean_merged_rarefy@tax_table)
upset_wall_swabs_final <- cbind(upset_wall_swabs, wall_swab_taxonomy)
upset_wall_swabs_final_genera <- upset_wall_swabs_final %>% add_count(Genus) %>% arrange(desc(n))
genera_for_order_setting <- tax_top(phy_wall_swabs_clean_merged_rarefy, n = 25, by = sum, rank = "Genus")

Figure_4 <- upset(
  data = upset_wall_swabs_final_genera,
  intersect = AGES,
  sort_sets = FALSE,
  name = "Age (Days)",
  set_sizes = (upset_set_size() + ylab("Total ASVs")),
  themes = upset_modify_themes(list("overall_sizes" = theme(axis.text.x = element_text(angle = 90)))),
  base_annotations = list(
    "Intersection size" = intersection_size(
      counts = FALSE,
      mapping = aes(fill = forcats::fct_explicit_na(factor(Genus, levels = genera_for_order_setting), na_level = "Other"))
    ) +
      scale_fill_manual(values = genus_palette, labels = ital) +
      labs(fill = "Genus") +
      ylab("Shared ASVs") +
      theme(legend.text = element_markdown())
  ),
  width_ratio = 0.1
)
ggsave(file.path(FIG, "Figure_4_upset_plots_genus_italic.png"), Figure_4, width = 13, height = 8, dpi = 300)
ggsave(file.path(FIG, "Figure_4_upset_plots_genus_italic.tiff"), Figure_4, width = 13, height = 8, dpi = 300, compression = "lzw")

# Counts from this same draw (quoted in the Results)
m <- as(otu_table(phy_wall_swabs_clean_merged_rarefy), "matrix")
if (taxa_are_rows(phy_wall_swabs_clean_merged_rarefy)) m <- t(m)
pres <- m[AGES, , drop = FALSE] > 0
pattern <- apply(pres, 2, function(x) paste(AGES[x], collapse = ","))
top <- sort(table(pattern), decreasing = TRUE)[1:5]
counts <- data.frame(
  stat = c(paste0("unique_day", AGES), "shared_all_six", "shared_23_to_80_not_9", paste0("top", 1:5)),
  value = c(sapply(AGES, function(a) sum(pattern == a)), sum(pattern == paste(AGES, collapse = ",")),
            sum(pattern == "23,38,53,65,80"), paste0(names(top), " = ", as.integer(top))))
write.csv(counts, file.path(OUT, "figure4_seed123_counts.csv"), row.names = FALSE)
cat("done\n")
