
#!/bin/bash

# ============================================================
# Project: Carbon Acquisition Ecological Strategies (CAES)
# Study: NEON-CAES
#
# Manuscript: Carbon acquisition ecological strategies link
# microbial community composition to soil carbon cycling
#
# Journal: The ISME Journal
# Author: Binu Mani Tripathi
#
# Workflow: Fungal ITS2 sequence processing
# Software: QIIME 2 (version 2025.4)
#
# ITS2 regions were extracted using ITSxpress, followed
# by denoising using DADA2. Denoised sequences were
# clustered at 97% sequence identity using VSEARCH.
# Taxonomy was assigned using the UNITE v10 classifier.
# ============================================================

set -e

# Activate the QIIME2 environment
conda activate qiime2-amplicon-2025.4

# Number of computational threads
THREADS=40

# UNITE v10 (99%) taxonomic classifier
CLASSIFIER="unite_ver10_99_all_19.02.2025-Q2-2024.10.qza"

# Sample metadata
METADATA="metadata_Fungi_NEON.txt"

# Manifest file
MANIFEST="manifest_Fungi.csv"


# ============================================================
# 1. Import paired-end sequences
# ============================================================

# Import raw paired-end ITS sequences
qiime tools import \
    --type 'SampleData[PairedEndSequencesWithQuality]' \
    --input-path "${MANIFEST}" \
    --output-path fungi-seqs.qza \
    --input-format PairedEndFastqManifestPhred33

# Summarize imported sequences
qiime demux summarize \
    --i-data fungi-seqs.qza \
    --o-visualization fungi-vis-demux.qzv


# ============================================================
# 2. Extract ITS2 regions using ITSxpress
# ============================================================

# Extract ITS2 regions and retain unmerged paired-end reads
qiime itsxpress trim-pair-output-unmerged \
    --i-per-sample-sequences fungi-seqs.qza \
    --p-region ITS2 \
    --o-trimmed its-trim-4-dada2-reads.qza \
    --p-threads ${THREADS}

# Summarize ITS2-trimmed sequences
qiime demux summarize \
    --i-data its-trim-4-dada2-reads.qza \
    --o-visualization its-trim-4-dada2-vis-demux.qzv


# ============================================================
# 3. Denoise sequences using DADA2
# ============================================================

# Denoise paired-end ITS2 sequences without fixed-length
# truncation to retain natural variation in ITS2 length
qiime dada2 denoise-paired \
    --i-demultiplexed-seqs its-trim-4-dada2-reads.qza \
    --p-trunc-len-f 0 \
    --p-trunc-len-r 0 \
    --o-representative-sequences its-rep-seqs-dada2.qza \
    --o-table its-table-dada2.qza \
    --o-denoising-stats its-stats-dada2.qza \
    --p-n-threads ${THREADS}


# ============================================================
# 4. Cluster denoised sequences at 97% sequence identity
# ============================================================

# Perform de novo OTU clustering using VSEARCH
qiime vsearch cluster-features-de-novo \
    --i-sequences its-rep-seqs-dada2.qza \
    --i-table its-table-dada2.qza \
    --p-perc-identity 0.97 \
    --o-clustered-table its-table-dada2-0_97_clust.qza \
    --o-clustered-sequences its-rep-seqs-dada2-0_97_clust.qza \
    --p-threads ${THREADS}


# ============================================================
# 5. Taxonomic classification
# ============================================================

# Assign taxonomy to representative OTU sequences
# using the UNITE v10 (99%) reference classifier
qiime feature-classifier classify-sklearn \
    --i-classifier "${CLASSIFIER}" \
    --i-reads its-rep-seqs-dada2-0_97_clust.qza \
    --o-classification its-taxonomy.qza

# Tabulate representative sequences and taxonomic assignments
qiime metadata tabulate \
    --m-input-file its-rep-seqs-dada2-0_97_clust.qza \
    --m-input-file its-taxonomy.qza \
    --o-visualization its-rep-seq-tax-merged.qzv


# ============================================================
# 6. Generate genus-level abundance table
# ============================================================

# Generate interactive taxonomic bar plots
qiime taxa barplot \
    --i-table its-table-dada2-0_97_clust.qza \
    --i-taxonomy its-taxonomy.qza \
    --m-metadata-file "${METADATA}" \
    --o-visualization its-dada2-0_97_clust-filtered-table-vis-bar.qzv

# Manual step:
# Open its-dada2-0_97_clust-filtered-table-vis-bar.qzv
# in QIIME 2 View (https://view.qiime2.org/).
#
# Select taxonomic level 6 (genus level) and download
# the corresponding CSV file (level-6.csv).
#
# The resulting genus-level abundance table was used
# for downstream qSIP and CAES analyses.


# ============================================================
# 7. Generate and export OTU-level abundance table
# ============================================================

# Transpose the OTU table
qiime feature-table transpose \
    --i-table its-table-dada2-0_97_clust.qza \
    --o-transposed-feature-table transposed-its-table-dada2-0_97_clust.qza

# Combine OTU abundances, representative sequences,
# and taxonomic assignments
qiime metadata tabulate \
    --m-input-file its-rep-seqs-dada2-0_97_clust.qza \
    --m-input-file its-taxonomy.qza \
    --m-input-file transposed-its-table-dada2-0_97_clust.qza \
    --o-visualization transposed-its-table-dada2-0_97_clust.qzv

# Export the combined OTU-level table
qiime tools export \
    --input-path transposed-its-table-dada2-0_97_clust.qzv \
    --output-path transposed-its-table-dada2-0_97_clust


# ============================================================
# 8. Deactivate QIIME2 environment
# ============================================================

conda deactivate

echo "Fungal ITS2 sequence processing completed."
