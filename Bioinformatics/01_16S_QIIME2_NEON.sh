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
# Workflow: 16S rRNA gene sequence processing
# Software: QIIME 2 (version 2025.4)
#
# Four Illumina MiSeq sequencing runs were processed
# independently using VSEARCH and Deblur. The resulting
# ASV tables and representative sequences were merged
# before taxonomic assignment.
# ============================================================

set -e

# Activate the QIIME2 environment
conda activate qiime2-2025.4

# Number of computational threads
THREADS=40

# SILVA 138 (99%) taxonomic classifier
CLASSIFIER="silva-138-99-nb-classifier.qza"

# Sample metadata
METADATA="NEON23-16S-metadata.txt"


# ============================================================
# 1. Process individual sequencing runs
# ============================================================

for RUN in 1 2 3 4
do

    echo "Processing sequencing run ${RUN}"

    # Import paired-end sequences
    qiime tools import \
        --type 'SampleData[PairedEndSequencesWithQuality]' \
        --input-path manifest_NEON23_run${RUN}.csv \
        --output-path run${RUN}-seqs.qza \
        --input-format PairedEndFastqManifestPhred33

    # Summarize imported sequences
    qiime demux summarize \
        --i-data run${RUN}-seqs.qza \
        --o-visualization run${RUN}-vis-demux.qzv

    # Merge paired-end reads using VSEARCH
    qiime vsearch merge-pairs \
        --i-demultiplexed-seqs run${RUN}-seqs.qza \
        --o-merged-sequences run${RUN}-joined-seq.qza

    # Summarize merged sequences
    qiime demux summarize \
        --i-data run${RUN}-joined-seq.qza \
        --o-visualization run${RUN}-vis-joined-seq.qzv

    # Denoise sequences using Deblur
    qiime deblur denoise-16S \
        --i-demultiplexed-seqs run${RUN}-joined-seq.qza \
        --p-trim-length 250 \
        --output-dir deblur-run${RUN} \
        --p-jobs-to-start ${THREADS}

    # Visualize Deblur statistics
    qiime deblur visualize-stats \
        --i-deblur-stats deblur-run${RUN}/stats.qza \
        --o-visualization run${RUN}-vis-deblur-stats.qzv

    # Tabulate representative sequences
    qiime feature-table tabulate-seqs \
        --i-data deblur-run${RUN}/representative_sequences.qza \
        --o-visualization run${RUN}-vis-deblur-rep-seq.qzv

    # Summarize ASV table
    qiime feature-table summarize \
        --i-table deblur-run${RUN}/table.qza \
        --o-visualization run${RUN}-vis-deblur-table.qzv

done


# ============================================================
# 2. Merge ASV tables and representative sequences
# ============================================================

# Merge ASV tables from the four sequencing runs
qiime feature-table merge \
    --i-tables deblur-run1/table.qza \
    --i-tables deblur-run2/table.qza \
    --i-tables deblur-run3/table.qza \
    --i-tables deblur-run4/table.qza \
    --o-merged-table table-NEON23-merged.qza

# Merge representative sequences from the four sequencing runs
qiime feature-table merge-seqs \
    --i-data deblur-run1/representative_sequences.qza \
    --i-data deblur-run2/representative_sequences.qza \
    --i-data deblur-run3/representative_sequences.qza \
    --i-data deblur-run4/representative_sequences.qza \
    --o-merged-data rep-seq-NEON23-merged.qza

# Summarize the merged ASV table
qiime feature-table summarize \
    --i-table table-NEON23-merged.qza \
    --o-visualization merged-NEON23-vis-table.qzv


# ============================================================
# 3. Taxonomic classification
# ============================================================

# Assign taxonomy using the SILVA 138 reference classifier
qiime feature-classifier classify-sklearn \
    --i-reads rep-seq-NEON23-merged.qza \
    --i-classifier "${CLASSIFIER}" \
    --o-classification merged.NEON23.tax.qza \
    --p-n-jobs ${THREADS}

# Tabulate merged representative sequences
qiime feature-table tabulate-seqs \
    --i-data rep-seq-NEON23-merged.qza \
    --o-visualization vis-NEON23-merged-rep-seq-no-taxa-silva-v138-1.qzv

# Tabulate representative sequences and taxonomic assignments
qiime metadata tabulate \
    --m-input-file rep-seq-NEON23-merged.qza \
    --m-input-file merged.NEON23.tax.qza \
    --o-visualization NEON23-rep-seq-tax-merged.qzv


# ============================================================
# 4. Generate genus-level abundance table
# ============================================================

# Generate interactive taxonomic bar plots
qiime taxa barplot \
    --i-table table-NEON23-merged.qza \
    --i-taxonomy merged.NEON23.tax.qza \
    --m-metadata-file "${METADATA}" \
    --o-visualization NEON23-rep-denoise-seqs-vis-bar.qzv

# Manual step:
# Open NEON23-rep-denoise-seqs-vis-bar.qzv in
# QIIME 2 View (https://view.qiime2.org/).
#
# Select taxonomic level 6 (genus level) and download
# the corresponding CSV file (level-6.csv).
#
# The resulting genus-level abundance table was used
# for downstream qSIP and CAES analyses.


# ============================================================
# 5. Generate and export ASV-level abundance table
# ============================================================

# Transpose the merged ASV table
qiime feature-table transpose \
    --i-table table-NEON23-merged.qza \
    --o-transposed-feature-table transposed-table-NEON23-merged.qza

# Combine ASV abundances, representative sequences,
# and taxonomic assignments
qiime metadata tabulate \
    --m-input-file rep-seq-NEON23-merged.qza \
    --m-input-file merged.NEON23.tax.qza \
    --m-input-file transposed-table-NEON23-merged.qza \
    --o-visualization transposed-table-NEON23-merged.qzv

# Export the combined ASV-level table
qiime tools export \
    --input-path transposed-table-NEON23-merged.qzv \
    --output-path transposed-table-NEON23-merged


# ============================================================
# 6. Deactivate QIIME2 environment
# ============================================================

conda deactivate

echo "16S rRNA gene sequence processing completed.
