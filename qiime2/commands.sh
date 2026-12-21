#!/usr/bin/env bash
# QIIME 2 command log for the three input artifacts used by the R analysis:
#   table-all-runs.qza, taxonomy-sv-all-runs.qza, phylogeny/rooted_tree.qza
#
# Reconstructed from the provenance recorded inside those three artifacts (each action, its inputs and
# every parameter value, defaults included). Parameters are written out in full so that the log shows
# exactly what was run, not only what differs from the defaults. Output file names are ours; the
# original intermediate files were not kept under these names.
#
# Software: QIIME 2 2022.2 for every step below except the classifier training (section 1), which ran in
# QIIME 2 2021.4 with RESCRIPt. The classifier was trained once and reused for all three runs.
#
# Reads: NCBI SRA BioProject PRJNA1477683. Each SRA sample_name is the QIIME 2 sample ID used here and in
# mapping_file_all_runs.txt. The samples were sequenced on three Illumina MiSeq runs and each run was
# denoised separately, as DADA2 learns its error model per run. qiime2/sample_runs.tsv gives the run of
# each of the 289 samples kept for analysis. 287 of them are on SRA; the other two (pectoral-fin-ulcer,
# spleen-fish-2) are fish tissue, are not part of this study and are dropped by the R scripts in any case.
#
# Differences from the original run:
#   * The original import read the demultiplexed FASTQ files from Illumina BaseSpace as a Casava 1.8
#     directory (CasavaOneEightSingleLanePerSampleDirFmt). Reads from SRA are imported with a manifest.
#   * Each original run also contained samples that were removed afterwards (step 3: controls, samples
#     outside this study, and samples that failed QC). Those samples are not on SRA. DADA2 learns its
#     error model from the first 1,000,000 reads of a run, so denoising only the SRA samples can give an
#     ASV table that differs slightly from the one analysed. ASV IDs are MD5 hashes of the sequences, so an
#     ASV found in both tables has the same ID.

set -euo pipefail

# ---------------------------------------------------------------------------------------------------------
# 1. Naive Bayes classifier: SILVA 138 SSURef NR99, trimmed to the 515F/806R V4 region (QIIME 2 2021.4)
# ---------------------------------------------------------------------------------------------------------
qiime rescript get-silva-data \
  --p-version '138' --p-target SSURef_NR99 \
  --p-include-species-labels --p-rank-propagation --p-download-sequences \
  --o-silva-sequences silva-138-ssu-nr99-rna-seqs.qza \
  --o-silva-taxonomy silva-138-ssu-nr99-tax.qza

qiime rescript cull-seqs \
  --i-sequences silva-138-ssu-nr99-rna-seqs.qza \
  --p-num-degenerates 5 --p-homopolymer-length 8 --p-n-jobs 1 \
  --o-clean-sequences silva-138-ssu-nr99-seqs-cleaned.qza

qiime rescript filter-seqs-length-by-taxon \
  --i-sequences silva-138-ssu-nr99-seqs-cleaned.qza \
  --i-taxonomy silva-138-ssu-nr99-tax.qza \
  --p-labels Archaea Bacteria Eukaryota --p-min-lens 900 1200 1400 \
  --o-filtered-seqs silva-138-ssu-nr99-seqs-filt.qza \
  --o-discarded-seqs silva-138-ssu-nr99-seqs-discard.qza

qiime rescript dereplicate \
  --i-sequences silva-138-ssu-nr99-seqs-filt.qza \
  --i-taxa silva-138-ssu-nr99-tax.qza \
  --p-mode uniq --p-perc-identity 1.0 --p-threads 1 --p-rank-handles silva --p-no-derep-prefix \
  --o-dereplicated-sequences silva-138-ssu-nr99-seqs-derep-uniq.qza \
  --o-dereplicated-taxa silva-138-ssu-nr99-tax-derep-uniq.qza

qiime feature-classifier extract-reads \
  --i-sequences silva-138-ssu-nr99-seqs-derep-uniq.qza \
  --p-f-primer GTGCCAGCMGCCGCGGTAA --p-r-primer GGACTACHVGGGTWTCTAAT \
  --p-trim-right 0 --p-trunc-len 0 --p-trim-left 0 --p-identity 0.8 \
  --p-min-length 50 --p-max-length 0 --p-n-jobs 1 --p-batch-size auto --p-read-orientation both \
  --o-reads silva-138-ssu-nr99-seqs-515f-806r.qza

qiime rescript dereplicate \
  --i-sequences silva-138-ssu-nr99-seqs-515f-806r.qza \
  --i-taxa silva-138-ssu-nr99-tax-derep-uniq.qza \
  --p-mode uniq --p-perc-identity 1.0 --p-threads 1 --p-rank-handles silva --p-no-derep-prefix \
  --o-dereplicated-sequences silva-138-ssu-nr99-seqs-515f-806r-uniq.qza \
  --o-dereplicated-taxa silva-138-ssu-nr99-tax-515f-806r-derep-uniq.qza

# Fits the classifier with fit-classifier-naive-bayes at its defaults (alpha 0.001, 8192 features,
# 7-mers, chunk size 20000) and evaluates it; the classifier output is the one used below.
qiime rescript evaluate-fit-classifier \
  --i-sequences silva-138-ssu-nr99-seqs-515f-806r-uniq.qza \
  --i-taxonomy silva-138-ssu-nr99-tax-515f-806r-derep-uniq.qza \
  --p-reads-per-batch auto --p-n-jobs 1 --p-confidence 0.7 \
  --o-classifier silva-138-99-515-806-nb-classifier.qza \
  --o-evaluation silva-138-99-515-806-nb-classifier-evaluation.qzv \
  --o-observed-taxonomy silva-138-99-515-806-nb-predicted-taxonomy.qza

# ---------------------------------------------------------------------------------------------------------
# 2. Per run: import, DADA2, taxonomy (QIIME 2 2022.2)
#    run1 sequenced/denoised 2022-03-22, run2 2022-06-23, run3 2022-06-24
#    manifest_runN.tsv: PairedEndFastqManifestPhred33V2 with columns sample-id, forward-absolute-filepath,
#    reverse-absolute-filepath, one row per sample of that run (sample IDs and runs in sample_runs.tsv).
# ---------------------------------------------------------------------------------------------------------
for RUN in run1 run2 run3; do
  qiime tools import \
    --type 'SampleData[PairedEndSequencesWithQuality]' \
    --input-format PairedEndFastqManifestPhred33V2 \
    --input-path manifest_${RUN}.tsv \
    --output-path ${RUN}_demux.qza

  qiime dada2 denoise-paired \
    --i-demultiplexed-seqs ${RUN}_demux.qza \
    --p-trunc-len-f 250 --p-trunc-len-r 250 \
    --p-trim-left-f 0 --p-trim-left-r 0 \
    --p-max-ee-f 2.0 --p-max-ee-r 2.0 \
    --p-trunc-q 2 --p-min-overlap 12 \
    --p-pooling-method independent --p-chimera-method consensus \
    --p-min-fold-parent-over-abundance 1.0 \
    --p-n-threads 0 --p-n-reads-learn 1000000 --p-hashed-feature-ids \
    --o-table ${RUN}_table.qza \
    --o-representative-sequences ${RUN}_rep-seqs.qza \
    --o-denoising-stats ${RUN}_denoising-stats.qza

  qiime feature-classifier classify-sklearn \
    --i-reads ${RUN}_rep-seqs.qza \
    --i-classifier silva-138-99-515-806-nb-classifier.qza \
    --p-reads-per-batch auto --p-n-jobs -1 --p-pre-dispatch '2*n_jobs' \
    --p-confidence 0.7 --p-read-orientation auto \
    --o-classification ${RUN}_taxonomy.qza

# ---------------------------------------------------------------------------------------------------------
# 3. Per run: keep the 289 samples used in the study (the original filter used a metadata file listing
#    them; sample_runs.tsv holds the same IDs), then keep the sequences still present in the table
# ---------------------------------------------------------------------------------------------------------
  qiime feature-table filter-samples \
    --i-table ${RUN}_table.qza \
    --m-metadata-file sample_runs.tsv \
    --p-where "[sequencing_run]='${RUN}'" \
    --p-min-frequency 0 --p-min-features 0 --p-filter-empty-features \
    --o-filtered-table ${RUN}_table_kept.qza

  qiime feature-table filter-seqs \
    --i-data ${RUN}_rep-seqs.qza \
    --i-table ${RUN}_table_kept.qza \
    --o-filtered-data ${RUN}_rep-seqs_kept.qza
done

# ---------------------------------------------------------------------------------------------------------
# 4. Merge the three runs (in the original order: run3, run1, run2)
# ---------------------------------------------------------------------------------------------------------
qiime feature-table merge \
  --i-tables run3_table_kept.qza run1_table_kept.qza run2_table_kept.qza \
  --p-overlap-method error_on_overlapping_sample \
  --o-merged-table table-all-runs.qza

qiime feature-table merge-seqs \
  --i-data run3_rep-seqs_kept.qza run1_rep-seqs_kept.qza run2_rep-seqs_kept.qza \
  --o-merged-data rep-seqs-all-runs.qza

# The taxonomy was merged from the per-run classifications before sample filtering, as in the original.
qiime feature-table merge-taxa \
  --i-data run3_taxonomy.qza run1_taxonomy.qza run2_taxonomy.qza \
  --o-merged-data taxonomy-sv-all-runs.qza

# ---------------------------------------------------------------------------------------------------------
# 5. Phylogeny (MAFFT, mask, FastTree, midpoint root)
# ---------------------------------------------------------------------------------------------------------
mkdir -p phylogeny
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences rep-seqs-all-runs.qza \
  --p-n-threads 10 --p-mask-max-gap-frequency 1.0 --p-mask-min-conservation 0.4 --p-no-parttree \
  --o-alignment phylogeny/alignment.qza \
  --o-masked-alignment phylogeny/masked_alignment.qza \
  --o-tree phylogeny/tree.qza \
  --o-rooted-tree phylogeny/rooted_tree.qza

# table-all-runs.qza, taxonomy-sv-all-runs.qza and phylogeny/rooted_tree.qza go in the repository root
# (the tree in phylogeny/), next to mapping_file_all_runs.txt. reanalysis/scripts/00_setup.R reads them.
