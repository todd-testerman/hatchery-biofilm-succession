# Shared paths for the revision scripts. Each script sources this file from its own folder, so the
# scripts can be run from any working directory, as long as they are run with Rscript:
#   Rscript revision/scripts/14_fig1_fig4_italics.R
# Inputs come from reanalysis/ (cache/phyloseq_objects.rds and the s0/s1 tables written by the
# reanalysis scripts); outputs go to revision/outputs, revision/figures and revision/tables.
# N_CORES sets the number of worker processes for the parallel scripts (19, 29, 44, 52). The results
# do not depend on it: every random draw is made before the work is split across workers, or is
# seeded inside each task.

.self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(.self) != 1) stop("Run this script with Rscript so it can find its own folder.")
SCRIPTS <- normalizePath(dirname(.self[1]), winslash = "/")
REPO <- normalizePath(file.path(SCRIPTS, "..", ".."), winslash = "/")
REAN <- file.path(REPO, "reanalysis")
REV  <- file.path(REPO, "revision")
OUT  <- file.path(REV, "outputs")
FIG  <- file.path(REV, "figures")
for (.d in c(OUT, FIG)) dir.create(.d, showWarnings = FALSE, recursive = TRUE)
N_CL <- as.integer(Sys.getenv("N_CORES", max(1, parallel::detectCores() - 1)))
rm(.self, .d)
