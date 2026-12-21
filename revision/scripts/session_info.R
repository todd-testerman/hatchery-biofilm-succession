# Writes sessionInfo.txt at the repository root: R and package versions for every package that the
# published scripts (reanalysis/scripts, revision/scripts) and Updated_2021_markdown_for_pub.Rmd load.
# Usage: Rscript revision/scripts/session_info.R

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "paths.R"))

pkgs <- c(
  # reanalysis and revision scripts
  "phyloseq", "qiime2R", "tidyverse", "microViz", "microbiome", "vegan", "permute", "lme4", "lmerTest",
  "pbkrtest", "emmeans", "btools", "ANCOMBC", "randomForest", "rsample", "ComplexUpset",
  "MicrobiotaProcess", "patchwork", "ggtext", "ggrepel", "openxlsx",
  # Updated_2021_markdown_for_pub.Rmd (Figures 2 and 3, Supplementary Figures 2-5, 7 and 8)
  "ggpubr", "viridis", "scales", "MicEco", "microbiomeutilities", "rstatix", "compositions",
  "pairwiseAdonis", "UpSetR", "metagMisc", "devEMF", "arsenal", "rmarkdown", "knitr"
)
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
suppressPackageStartupMessages(for (p in setdiff(pkgs, missing)) library(p, character.only = TRUE))

out <- c(capture.output(sessionInfo()),
         if (length(missing)) c("", paste("Not installed here:", paste(missing, collapse = ", "))))
writeLines(out, file.path(REPO, "sessionInfo.txt"))
cat(out, sep = "\n")
