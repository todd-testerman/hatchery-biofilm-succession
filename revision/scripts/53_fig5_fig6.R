# Figures 5 and 6 from the ANCOM-BC2 model of age in days (ancombc2_age_permutation_genus_v2.csv).
#   Figure 5: LFC per 10 days against the whole-raceway permutation p for all 280 genera; genera with
#     BH q < 0.05 are black and labelled, the rest grey.
#   Figure 6: raceway mean relative abundance against age for the six genera named in the Abstract, all
#     BH q < 0.05: three that decreased (top row) and three that increased (bottom row). The plotted
#     values are written to fig6_raceway_means.csv.

suppressPackageStartupMessages({ library(phyloseq); library(tidyverse); library(ggrepel); library(ggtext) })
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))  # REAN, REV, OUT, FIG, N_CL
AGES <- c(9, 23, 38, 53, 65, 80)
is_genus <- function(x) grepl("^[A-Z][a-z]+$", x) & x != "Chloroplast"
pretty_name <- function(x) {
  x <- gsub("_", " ", x)
  bin <- grepl(" (Kingdom|Phylum|Class|Order|Family)$", x)
  ifelse(bin, paste("Unclassified", sub(" (Kingdom|Phylum|Class|Order|Family)$", "", x)), x)
}

# ---------------- Figure 5 ----------------
a <- read.csv(file.path(OUT, "ancombc2_age_permutation_genus_v2.csv"))
stopifnot(nrow(a) == 280, !anyNA(a$lfc_10d), !anyNA(a$p_perm))
LV <- c("Significant (false discovery rate 5%)", "Not significant")
a <- a %>% mutate(name = pretty_name(taxon), fdr = q_BH_perm < 0.05,
                  tier = factor(ifelse(fdr, LV[1], LV[2]), levels = LV),
                  face = ifelse(is_genus(taxon), "italic", "plain")) %>% arrange(desc(tier))
stopifnot(sum(a$fdr) == 19, sum(a$fdr & a$lfc_10d > 0) == 14, sum(a$fdr & a$lfc_10d < 0) == 5)
no_nudge <- c("Haliscomenobacter", "WPS-2", "mle1-27")
lab <- a %>% filter(fdr) %>%
  mutate(nx = case_when(taxon %in% no_nudge ~ 0, lfc_10d < 0 ~ -0.05, taxon == "JGI_0001001-H03" ~ 0.30,
                        taxon == "Nannocystis" ~ 0.07, grepl("Microscillaceae", taxon) ~ 0.24, lfc_10d < 0.37 ~ -0.14, TRUE ~ 0.14),
         ny = case_when(taxon %in% no_nudge ~ 0, lfc_10d < 0 ~ 0.16, taxon == "JGI_0001001-H03" ~ 0.02,
                        taxon == "Nannocystis" ~ 0.24, grepl("Microscillaceae", taxon) ~ -0.12, TRUE ~ 0))
Figure_5 <- ggplot(a, aes(x = lfc_10d, y = -log10(p_perm))) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(aes(fill = tier, size = tier), shape = 21, colour = "white", stroke = 0.4) +
  geom_text_repel(data = lab, aes(label = name, fontface = face), size = 2.8, colour = "grey15",
                  nudge_x = lab$nx, nudge_y = lab$ny, min.segment.length = 0, box.padding = 0.4,
                  point.padding = 0.3, segment.size = 0.3, segment.colour = "grey45", max.overlaps = Inf,
                  force = 2, max.iter = 50000, seed = 11) +
  scale_fill_manual(values = c("black", "grey68"), name = NULL, drop = FALSE) +
  scale_size_manual(values = c(2.6, 1.9), name = NULL, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = 0.09)) +
  scale_y_continuous(breaks = 0:6, expand = expansion(mult = c(0.02, 0.07))) +
  labs(x = "Log fold change per 10 days of biofilm age (ANCOM-BC2)", y = expression(-log[10]~"(permutation p)")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        legend.margin = margin(1, 6, 1, 6), legend.text = element_text(size = 9))
ggsave(file.path(FIG, "Figure_5_ancombc2_age.png"), Figure_5, width = 7.5, height = 6, dpi = 300)
ggsave(file.path(FIG, "Figure_5_ancombc2_age.tiff"), Figure_5, width = 7.5, height = 6, dpi = 300, compression = "lzw")

# ---------------- Figure 6 ----------------
SIX <- c("Caulobacter", "Pseudomonas", "Bdellovibrio", "Haliscomenobacter", "Haliangium", "Nannocystis")
s6 <- a[match(SIX, a$taxon), ]
stopifnot(!anyNA(s6$taxon), all(s6$fdr), all(s6$lfc_10d[1:3] < 0), all(s6$lfc_10d[4:6] > 0))

ps <- readRDS(file.path(REAN, "cache", "phyloseq_objects.rds"))$ws_clean
sd <- data.frame(sample_data(ps)); sd$Raceway <- as.character(sd$Raceway)
sd$Age <- as.numeric(as.character(sd$Maturity_Days))
tt <- as.data.frame(as(tax_table(ps), "matrix"))
otu <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) otu <- t(otu)
otu <- otu[, rownames(sd)]
stopifnot(nsamples(ps) == 123, all(SIX %in% tt$Genus))
ra_gen <- sweep(rowsum(otu, tt$Genus), 2, colSums(otu), "/") * 100

sel <- tibble(taxon = SIX, dir = rep(c("Decreased with age", "Increased with age"), each = 3)) %>%
  mutate(strip = paste0("*", taxon, "*<br><span style='font-size:7.5pt; color:#444444'>", dir, "</span>"))
ra_sel <- ra_gen[SIX, , drop = FALSE]; rownames(ra_sel) <- sel$strip
swab <- as.data.frame(t(ra_sel)) %>% mutate(Raceway = sd$Raceway, Age = sd$Age) %>%
  pivot_longer(all_of(sel$strip), names_to = "strip", values_to = "ra") %>%
  left_join(sel %>% select(strip, taxon), by = "strip") %>% mutate(strip = factor(strip, levels = sel$strip))
rw <- swab %>% group_by(taxon, strip, Raceway, Age) %>% summarise(ra = mean(ra), n_swabs = n(), .groups = "drop")
ag <- rw %>% group_by(strip, Age) %>% summarise(ra = mean(ra), .groups = "drop")
stopifnot(n_distinct(rw$Raceway) == 17, nrow(rw) == 17 * 6)
old_csv <- file.path(OUT, "fig6_raceway_means.csv")
write.csv(rw %>% select(taxon, Raceway, Age, mean_pct = ra, n_swabs) %>% arrange(taxon, Age, Raceway),
          old_csv, row.names = FALSE)

sqrt_breaks <- function(lim) {
  b <- if (lim[2] > 10) c(0, 1, 5, 10, 20, 30, 50) else if (lim[2] > 1) c(0, 0.1, 0.5, 1, 2, 5) else c(0, 0.01, 0.05, 0.1, 0.2, 0.5)
  b[b <= lim[2]]
}
Figure_6 <- ggplot(mapping = aes(x = Age, y = ra)) +
  geom_point(data = swab, aes(colour = "Individual swab"), size = 0.6, alpha = 0.6,
             position = position_jitter(width = 1.5, height = 0, seed = 1)) +
  geom_line(data = ag, aes(linetype = "Mean of raceway means"), colour = "grey20", linewidth = 0.6) +
  geom_point(data = rw, aes(fill = "Raceway mean"), shape = 21, colour = "white", size = 2.4, stroke = 0.5) +
  facet_wrap(~ strip, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = c("Individual swab" = "grey70"), name = NULL) +
  scale_fill_manual(values = c("Raceway mean" = "grey20"), name = NULL) +
  scale_linetype_manual(values = c("Mean of raceway means" = "solid"), name = NULL) +
  guides(fill = guide_legend(order = 1, override.aes = list(size = 2.6)),
         colour = guide_legend(order = 2, override.aes = list(size = 1.4, alpha = 1)),
         linetype = guide_legend(order = 3, override.aes = list(colour = "grey20"))) +
  scale_x_continuous(breaks = AGES, limits = c(5, 84)) +
  scale_y_sqrt(breaks = sqrt_breaks, labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0.02, 0.08))) +
  expand_limits(y = 0) +
  labs(x = "Biofilm age (days)", y = "Relative abundance (square-root scale)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95", colour = "grey80"),
        strip.text = element_markdown(size = 9.5, lineheight = 1.1, margin = margin(3, 2, 3, 2)),
        axis.text = element_text(size = 8), legend.position = "bottom",
        legend.text = element_text(size = 9), legend.margin = margin(0, 6, 0, 6))
ggsave(file.path(FIG, "Figure_6_raceway_trajectories.png"), Figure_6, width = 7.5, height = 5.4, dpi = 300)
ggsave(file.path(FIG, "Figure_6_raceway_trajectories.tiff"), Figure_6, width = 7.5, height = 5.4, dpi = 300, compression = "lzw")
print(rw %>% group_by(taxon, Age) %>% summarise(lo = min(ra), hi = max(ra), .groups = "drop") %>%
        mutate(across(c(lo, hi), ~ round(.x, 3))) %>% as.data.frame())
cat("done\n")
