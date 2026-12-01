# ============================================================
# Project: Carbon Acquisition Ecological Strategies (CAES)
# Study: NEON-CAES
#
# Manuscript: Carbon acquisition ecological strategies link
# microbial community composition to soil carbon cycling
#
# Journal: The ISME Journal
# Script author: Binu M. Tripathi
#
# Analysis: Cross-ecosystem patterns of microbial community
# composition and substrate C assimilation.
#
# Outputs:
#   - Community composition and C assimilation ordinations
#     (Figures S1a-b)
#   - Ecosystem-specific C assimilation patterns (Figure 3a-c)
#   - Substrate-specific C assimilation patterns (Figures S2a-c)
#   - Pairwise PERMANOVA comparisons (Table S2)
#   - Correlations between cumulative C mineralization
#     and C assimilation ordination axes
#
# Input files:
#   unfrac_taxonomy.csv
#   unfrac_rel_abund.csv
#   unfrac_metadata.csv
#   genus_13c_eaf.csv
#   frac_metadata.csv
#   respiration_and_mbc.csv
#
# Run from the repository root; input CSV files are in Data/.
# Package dependencies: see README.md.
# ============================================================

DATA_DIR <- "Data"

library(tidyverse)
library(vegan)
library(ape)
library(pairwiseAdonis)


tax <- read.csv(file.path(DATA_DIR, "unfrac_taxonomy.csv"), header = TRUE)


tax_all <- tax %>% separate(taxon, c("domain", "phylum", "class", "order", "family", "genus"), 
                            sep = ".[a-z]__",  extra = "drop", fill = "right", remove = FALSE)

tax_all[,2:7] <- gsub("d__", "", gsub(".__", "", unlist(tax_all[,2:7])))

# Replace uncultured or unknown taxonomic labels with empty strings.
for (col in 2:ncol(tax_all)) {
  for (row in 1:nrow(tax_all)) {
    if (grepl("uncultured",tax_all[row,col],ignore.case = TRUE)) {
      tax_all[row,col] <- ""
    }
    if (grepl("unknown",tax_all[row,col],ignore.case = TRUE)) {
      tax_all[row,col] <- ""
    }
  }
}

# Convert empty taxonomic labels to missing values.
tax_all2 <- as.data.frame(apply(tax_all, 2, function(x) gsub("^$|^ $", NA, x)))

# Remove columns containing only 'NA'
col_to_remove <- c()

for (col in 2:ncol(tax_all2)) {
  x <- sum(is.na(tax_all2[,col]))/nrow(tax_all2)
  if (x == 1) {
    col_to_remove <- c(col_to_remove, col)
  }
}

if (length(col_to_remove) > 0) {
  tax_all3 <- tax_all2[,-col_to_remove]
} else {
  tax_all3 <- tax_all2
}

# Set taxonomic annotations as character variables

for (col in 2:ncol(tax_all3)) {
  tax_all3[,col] <- as.character(tax_all3[,col])
}


# Assign unique labels to unresolved taxonomic ranks using the last known rank.
tax_filled <- tax_all3
counters <- list()  # counts per last_known_rank label

for (row in 1:nrow(tax_filled)) {
  last_real <- NA_character_
  
  for (col in 2:ncol(tax_filled)) {  # assuming col1 is 'taxon' or ID
    val <- tax_filled[row, col]
    
    if (!is.na(val) && nzchar(val)) {
      # update last non-NA label
      last_real <- val
      
    } else { 
      # val is NA or empty → try to fill
      if (!is.na(last_real)) {
        
        # if last_real is already "unassigned X_1", just propagate down
        if (grepl("^unassigned\\s+", last_real, ignore.case = TRUE)) {
          tax_filled[row, col] <- last_real
          
        } else {
          # create / increment a counter for this last_real label
          key <- last_real
          if (is.null(counters[[key]])) {
            counters[[key]] <- 1L
          } else {
            counters[[key]] <- counters[[key]] + 1L
          }
          
          new_lab <- paste0("unassigned ", last_real, "_", counters[[key]])
          tax_filled[row, col] <- new_lab
          last_real <- new_lab  # deeper levels keep same "unassigned X_i"
        }
      }
    }
  }
}

taxonomy <- tax_filled


metadata <- read_csv(file.path(DATA_DIR, "unfrac_metadata.csv"))


####################################################################################################
############################## Community composition-PCOA ##############################
####################################################################################################
#Figure S1a

unfract<-read_csv(file.path(DATA_DIR, "unfrac_rel_abund.csv"))

unfract[1:10,1:10]
dim(unfract)

comm<-unfract%>%
  pivot_longer(cols = -Sample, names_to = "taxon", values_to = "count")%>%
  inner_join(taxonomy, by = c("taxon"))%>%
  dplyr::select(Sample, taxon, count, domain)%>%
  filter(domain %in% c("Bacteria", "Fungi"))%>%
  dplyr::select(Sample, taxon, count)%>%
  pivot_wider(names_from = taxon,values_from = count)%>%
  column_to_rownames(var = "Sample")


# Retain the original 2268 taxon columns used in the manuscript.
# Verify the expected input dimensions rather than silently selecting a different set.
stopifnot(ncol(comm) == 2268L)
community <- comm[1:2268]

# Verify exact agreement between community and metadata sample order.
stopifnot(identical(rownames(community), metadata$Sample))
dim(community)
# Perform PERMANOVA using the original sequential tests and 999 permutations. 
unfract.h<-decostand(community, method = "hellinger")
bray<-vegdist(unfract.h,method="bray")
perm<-adonis2(bray~ecosystem*treatment,data=metadata, permutations=999, by = "terms")
perm

# Perform principal coordinate analysis (PCoA).
braypcoa<-pcoa(bray)
summary(braypcoa)
braypcoa$values
#PCoA 1 28.2%
#PCoA 2 16.1%
#PCoA 3 6.6% 
pcoascores<-braypcoa$vectors
pcoaaxes<-pcoascores[,1:3]
unfract<-cbind(community,pcoaaxes)

unfract=cbind(unfract, metadata)

colvec1 <- c("#87AEDF","#6DBC86","#B1AF64","#DB9D85")
shavec <- c(16, 17, 15)

figS1a <- ggplot(unfract,aes(x=Axis.1,y=Axis.2, shape = ecosystem))+ 
  geom_point(aes(color=treatment),size=6) + theme_bw() + theme(panel.grid = element_blank()) +
  xlab(bquote('PCoA Axis 1 (28.2%)')) + 
  ylab(bquote('PCoA Axis 2 (16.1%)')) + 
  scale_x_continuous(breaks = seq(-0.2, 0.35, by = 0.2)) +
  scale_y_continuous(breaks = seq(-0.2, 0.35, by = 0.2)) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent', size = 1.2)) + 
  theme(axis.text = element_text(colour = 'black', size = 16), axis.ticks = element_line(colour = 'black', size = 0.6), 
        legend.background = element_blank(), legend.box.background= element_blank(), legend.key = element_rect(fill = NA, color = NA),
        axis.title = element_text(size = 18), legend.key.size = unit(0.9, 'cm'), legend.text = element_text(size=14), legend.title=element_text(size=20),
        axis.ticks.x = element_line(size=0.8), axis.ticks.y = element_line(size=0.8), axis.ticks.length = unit(0.18, 'cm') ) + 
  scale_shape_manual(name = "Ecosystem", values = shavec) +  
  scale_color_manual(name = "Substrate", values=colvec1) 
print(figS1a)


####################################################################################################
############################## C-Assimilation-PCOA ##############################
####################################################################################################
#Figure S1b

# Prepare sample-by-taxon EAF matrix. Two genera are excluded as in the
# original analysis; missing entries after reshaping are replaced with zero.
eaf_wide <- read.csv(file.path(DATA_DIR, "genus_13C_eaf.csv"), header = TRUE)%>%
  dplyr::filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  dplyr::filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, EAF, ecosystem, treatment)%>%
  na.omit()%>%
  dplyr::rename(sample = IDs)%>%
  dplyr::select(sample, taxon, EAF)%>%
  pivot_wider(names_from = taxon,values_from = EAF)%>%
  dplyr::mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
  column_to_rownames(var = "sample")

# Retain taxa with nonzero column sums (original filtering rule).
# For nonnegative EAF, this removes only all-zero columns.
eaf_wide_nz <- eaf_wide[, colSums(eaf_wide, na.rm = TRUE) != 0, drop = FALSE]

metadata_eaf <- read.csv(file.path(DATA_DIR, "frac_metadata.csv"), row.names=1)
metadata_eaf_aligned <- metadata_eaf[rownames(eaf_wide_nz), , drop = FALSE]


# Retain the original 513 taxon columns used in the manuscript.
stopifnot(ncol(eaf_wide_nz) == 513L)
eaf_df <- eaf_wide_nz[1:513]

# Verify metadata alignment and check for negative EAF values.
stopifnot(all(rownames(eaf_df) %in% rownames(metadata_eaf)))
stopifnot(identical(rownames(eaf_df), rownames(metadata_eaf_aligned)))
if (any(as.matrix(eaf_df) < 0, na.rm = TRUE)) {
  warning("Negative EAF values detected; verify suitability for Bray-Curtis.")
}
# The original analysis is retained; no EAF values are modified.
dim(eaf_df)
# Perform PERMANOVA using the original sequential tests and 999 permutations. 
# Calculate Bray-Curtis dissimilarity on taxon-specific EAF profiles.
# Object name euc is retained from the original workflow.
euc<-vegdist(eaf_df, method="bray")
perm<-adonis2(euc~ecosystem*treatment,data=metadata_eaf_aligned, permutations=999, by = "terms")
perm

# Perform principal coordinate analysis (PCoA).
eucpcoa<-pcoa(euc)
summary(eucpcoa)
eucpcoa$values
#PCoA 1 23.1%
#PCoA 2 11.2%
#PCoA 3 8.6% 
eucpcoascores<-eucpcoa$vectors
eucpcoaaxes<-eucpcoascores[,1:3]


eaf_wide_nz<-cbind(eaf_wide_nz,eucpcoaaxes)

eaf_wide_nz=cbind(eaf_wide_nz, metadata_eaf_aligned)

colvec1 <- c("#6DBC86","#B1AF64","#DB9D85")
shavec <- c(16, 17, 15)


figS1b <- ggplot(eaf_wide_nz,aes(x=Axis.1,y=Axis.2, shape = ecosystem))+ 
  geom_point(aes(color=treatment),size=6) + theme_bw() + theme(panel.grid = element_blank()) +
  xlab(bquote('PCoA Axis 1 (23.1%)')) + 
  ylab(bquote('PCoA Axis 2 (11.2%)')) + 
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent', size = 1.2)) + 
  theme(axis.text = element_text(colour = 'black', size = 16), axis.ticks = element_line(colour = 'black', size = 0.6), 
        legend.background = element_blank(), legend.box.background= element_blank(), legend.key = element_rect(fill = NA, color = NA),
        axis.title = element_text(size = 18), legend.key.size = unit(0.9, 'cm'), legend.text = element_text(size=14), legend.title=element_text(size=20),
        axis.ticks.x = element_line(size=0.8), axis.ticks.y = element_line(size=0.8), axis.ticks.length = unit(0.18, 'cm') ) + 
  scale_shape_manual(name = "Ecosystem", values = shavec) +  
  scale_color_manual(name = "Substrate", values=colvec1) 
print(figS1b)


#Table S2
meta_forest <- metadata_eaf_aligned %>%
  filter(ecosystem == "Forest")

euc_forest <- as.dist(as.matrix(euc)[rownames(meta_forest), rownames(meta_forest)])

pairwise.adonis2(euc_forest ~ treatment,
                 data = meta_forest,
                 permutations = 999)

meta_prairie <- metadata_eaf_aligned %>%
  filter(ecosystem == "Prairie")

euc_prairie <- as.dist(as.matrix(euc)[rownames(meta_prairie), rownames(meta_prairie)])

pairwise.adonis2(euc_prairie ~ treatment,
                 data = meta_prairie,
                 permutations = 999)


meta_steppe <- metadata_eaf_aligned %>%
  filter(ecosystem == "Steppe")

euc_steppe <- as.dist(as.matrix(euc)[rownames(meta_steppe), rownames(meta_steppe)])

pairwise.adonis2(euc_steppe ~ treatment,
                 data = meta_steppe,
                 permutations = 999)


# DOC
meta_DOC <- metadata_eaf_aligned %>%
  filter(treatment == "DOC")

euc_DOC <- as.dist(as.matrix(euc)[rownames(meta_DOC), rownames(meta_DOC)])

pairwise_DOC <- pairwise.adonis2(
  euc_DOC ~ ecosystem,
  data = meta_DOC,
  permutations = 999
)

pairwise_DOC


# Litter
meta_Litter <- metadata_eaf_aligned %>%
  filter(treatment == "Litter")

euc_Litter <- as.dist(as.matrix(euc)[rownames(meta_Litter), rownames(meta_Litter)])

pairwise_Litter <- pairwise.adonis2(
  euc_Litter ~ ecosystem,
  data = meta_Litter,
  permutations = 999
)

pairwise_Litter


# Necromass
meta_Necromass <- metadata_eaf_aligned %>%
  filter(treatment == "Necromass")

euc_Necromass <- as.dist(as.matrix(euc)[rownames(meta_Necromass), rownames(meta_Necromass)])

pairwise_Necromass <- pairwise.adonis2(
  euc_Necromass ~ ecosystem,
  data = meta_Necromass,
  permutations = 999
)

pairwise_Necromass

# Figure 3a
# Perform principal coordinate analysis (PCoA).
euc_forest_pcoa<-pcoa(euc_forest)
summary(euc_forest_pcoa)
euc_forest_pcoa$values
#PCoA 1 24.3%
#PCoA 2 18.5%
#PCoA 3 11.1% 
euc_forest_pcoascores<-euc_forest_pcoa$vectors
euc_forest_pcoaaxes<-euc_forest_pcoascores[,1:3]

# Prepare sample-by-taxon EAF matrix. Two genera are excluded as in the
# original analysis; missing entries after reshaping are replaced with zero.
eaf_wide <- read.csv(file.path(DATA_DIR, "genus_13C_eaf.csv"), header = TRUE)%>%
  dplyr::filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  dplyr::filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, EAF, ecosystem, treatment)%>%
  na.omit()%>%
  dplyr::rename(sample = IDs)%>%
  dplyr::select(sample, taxon, EAF)%>%
  pivot_wider(names_from = taxon,values_from = EAF)%>%
  dplyr::mutate(across(where(is.numeric), ~replace_na(., 0))) %>%
  column_to_rownames(var = "sample")

# Retain taxa with nonzero column sums (original filtering rule).
# For nonnegative EAF, this removes only all-zero columns.
eaf_wide_nz <- eaf_wide[, colSums(eaf_wide, na.rm = TRUE) != 0, drop = FALSE]

forest_eaf <- eaf_wide_nz[rownames(meta_forest), , drop = FALSE]

forest_eaf_wide_nz<-cbind(forest_eaf,euc_forest_pcoaaxes)

forest_eaf_wide_nz=cbind(forest_eaf_wide_nz, meta_forest)

colvec1 <- c("#6DBC86","#B1AF64","#DB9D85")
shavec <- 16


fig3a <- ggplot(forest_eaf_wide_nz,aes(x=Axis.1,y=Axis.2, shape = ecosystem))+ 
  geom_point(aes(color=treatment),size=6) + theme_bw() + theme(panel.grid = element_blank()) +
  xlab(bquote('PCoA Axis 1 (24.3%)')) + 
  ylab(bquote('PCoA Axis 2 (18.5%)')) + 
  scale_x_continuous(breaks = seq(-1, 1, by = 0.2)) +
  scale_y_continuous(breaks = seq(-1, 1, by = 0.2)) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent', size = 1.2)) + 
  theme(axis.text = element_text(colour = 'black', size = 16), axis.ticks = element_line(colour = 'black', size = 0.6), 
        legend.background = element_blank(), legend.box.background= element_blank(), legend.key = element_rect(fill = NA, color = NA),
        axis.title = element_text(size = 18), legend.key.size = unit(0.9, 'cm'), legend.text = element_text(size=14), legend.title=element_text(size=20),
        axis.ticks.x = element_line(size=0.8), axis.ticks.y = element_line(size=0.8), axis.ticks.length = unit(0.18, 'cm') ) + 
  scale_shape_manual(name = "Ecosystem", values = shavec) +  
  scale_color_manual(name = "Substrate", values=colvec1) 
print(fig3a)


#Figure 3b
# Perform principal coordinate analysis (PCoA).
euc_prairie_pcoa<-pcoa(euc_prairie)
summary(euc_prairie_pcoa)
euc_prairie_pcoa$values
#PCoA 1 21.9%
#PCoA 2 20.1%
#PCoA 3 11.4% 
euc_prairie_pcoascores<-euc_prairie_pcoa$vectors
euc_prairie_pcoaaxes<-euc_prairie_pcoascores[,1:3]

prairie_eaf <- eaf_wide_nz[rownames(meta_prairie), , drop = FALSE]

prairie_eaf_wide_nz<-cbind(prairie_eaf,euc_prairie_pcoaaxes)

prairie_eaf_wide_nz=cbind(prairie_eaf_wide_nz, meta_prairie)

colvec1 <- c("#6DBC86","#B1AF64","#DB9D85")
shavec <- 17


fig3b <- ggplot(prairie_eaf_wide_nz,aes(x=Axis.1,y=Axis.2, shape = ecosystem))+ 
  geom_point(aes(color=treatment),size=6) + theme_bw() + theme(panel.grid = element_blank()) +
  xlab(bquote('PCoA Axis 1 (21.9%)')) + 
  ylab(bquote('PCoA Axis 2 (20.1%)')) + 
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent', size = 1.2)) + 
  theme(axis.text = element_text(colour = 'black', size = 16), axis.ticks = element_line(colour = 'black', size = 0.6), 
        legend.background = element_blank(), legend.box.background= element_blank(), legend.key = element_rect(fill = NA, color = NA),
        axis.title = element_text(size = 18), legend.key.size = unit(0.9, 'cm'), legend.text = element_text(size=14), legend.title=element_text(size=20),
        axis.ticks.x = element_line(size=0.8), axis.ticks.y = element_line(size=0.8), axis.ticks.length = unit(0.18, 'cm') ) + 
  scale_shape_manual(name = "Ecosystem", values = shavec) +  
  scale_color_manual(name = "Substrate", values=colvec1) 
print(fig3b)


#Figure 3c
# Perform principal coordinate analysis (PCoA).
euc_steppe_pcoa<-pcoa(euc_steppe)
summary(euc_steppe_pcoa)
euc_steppe_pcoa$values
#PCoA 1 27.8%
#PCoA 2 19.1%
#PCoA 3 14.1% 
euc_steppe_pcoascores<-euc_steppe_pcoa$vectors
euc_steppe_pcoaaxes<-euc_steppe_pcoascores[,1:3]

steppe_eaf <- eaf_wide_nz[rownames(meta_steppe), , drop = FALSE]

steppe_eaf_wide_nz<-cbind(steppe_eaf,euc_steppe_pcoaaxes)

steppe_eaf_wide_nz=cbind(steppe_eaf_wide_nz, meta_steppe)

colvec1 <- c("#6DBC86","#B1AF64","#DB9D85")
shavec <- 15


fig3c <- ggplot(steppe_eaf_wide_nz,aes(x=Axis.1,y=Axis.2, shape = ecosystem))+ 
  geom_point(aes(color=treatment),size=6) + theme_bw() + theme(panel.grid = element_blank()) +
  xlab(bquote('PCoA Axis 1 (27.8%)')) + 
  ylab(bquote('PCoA Axis 2 (19.1%)')) + 
  scale_x_continuous(breaks = seq(-1, 1, by = 0.1)) +
  scale_y_continuous(breaks = seq(-1, 1, by = 0.1)) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent', size = 1.2)) + 
  theme(axis.text = element_text(colour = 'black', size = 16), axis.ticks = element_line(colour = 'black', size = 0.6), 
        legend.background = element_blank(), legend.box.background= element_blank(), legend.key = element_rect(fill = NA, color = NA),
        axis.title = element_text(size = 18), legend.key.size = unit(0.9, 'cm'), legend.text = element_text(size=14), legend.title=element_text(size=20),
        axis.ticks.x = element_line(size=0.8), axis.ticks.y = element_line(size=0.8), axis.ticks.length = unit(0.18, 'cm') ) + 
  scale_shape_manual(name = "Ecosystem", values = shavec) +  
  scale_color_manual(name = "Substrate", values=colvec1) 
print(fig3c)


#Figure S2a
# Perform principal coordinate analysis (PCoA).
euc_DOC_pcoa<-pcoa(euc_DOC)
summary(euc_DOC_pcoa)
euc_DOC_pcoa$values
#PCoA 1 40.0%
#PCoA 2 25.4%
#PCoA 3 5.2% 
euc_DOC_pcoascores<-euc_DOC_pcoa$vectors
euc_DOC_pcoaaxes<-euc_DOC_pcoascores[,1:3]

DOC_eaf <- eaf_wide_nz[rownames(meta_DOC), , drop = FALSE]

DOC_eaf_wide_nz<-cbind(DOC_eaf,euc_DOC_pcoaaxes)

DOC_eaf_wide_nz=cbind(DOC_eaf_wide_nz, meta_DOC)

colvec1 <- "#6DBC86"
shavec <- c(16, 17, 15)


figS2a <- ggplot(DOC_eaf_wide_nz,aes(x=Axis.1,y=Axis.2, shape = ecosystem))+ 
  geom_point(aes(color=treatment),size=6) + theme_bw() + theme(panel.grid = element_blank()) +
  xlab(bquote('PCoA Axis 1 (40.0%)')) + 
  ylab(bquote('PCoA Axis 2 (25.4%)')) + 
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent', size = 1.2)) + 
  theme(axis.text = element_text(colour = 'black', size = 16), axis.ticks = element_line(colour = 'black', size = 0.6), 
        legend.background = element_blank(), legend.box.background= element_blank(), legend.key = element_rect(fill = NA, color = NA),
        axis.title = element_text(size = 18), legend.key.size = unit(0.9, 'cm'), legend.text = element_text(size=14), legend.title=element_text(size=20),
        axis.ticks.x = element_line(size=0.8), axis.ticks.y = element_line(size=0.8), axis.ticks.length = unit(0.18, 'cm') ) + 
  scale_shape_manual(name = "Ecosystem", values = shavec) +  
  scale_color_manual(name = "Substrate", values=colvec1) 
print(figS2a)

#Correlation between cumulative 13C mineralization and Axis2 of community-level assimilation patterns for DOC 
euc_DOC_pcoaaxes_ex <- as.data.frame(euc_DOC_pcoascores[, 1:3])
euc_DOC_pcoaaxes_ex <- cbind(IDs = rownames(euc_DOC_pcoaaxes_ex), euc_DOC_pcoaaxes_ex)
rownames(euc_DOC_pcoaaxes_ex) <- NULL

cmin_doc_pcoa <- read_csv(file.path(DATA_DIR, "respiration_and_mbc.csv"))%>%
  dplyr::rename(IDs = Sample)%>%
  inner_join(., euc_DOC_pcoaaxes_ex, by="IDs" )

cor.test(cmin_doc_pcoa$Cumm_C_min, cmin_doc_pcoa$Axis.2, method = "spearman")

#Figure S2b
# Perform principal coordinate analysis (PCoA).
euc_Litter_pcoa<-pcoa(euc_Litter)
summary(euc_Litter_pcoa)
euc_Litter_pcoa$values
#PCoA 1 33.1%
#PCoA 2 17.2%
#PCoA 3 10.2% 
euc_Litter_pcoascores<-euc_Litter_pcoa$vectors
euc_Litter_pcoaaxes<-euc_Litter_pcoascores[,1:3]

Litter_eaf <- eaf_wide_nz[rownames(meta_Litter), , drop = FALSE]

Litter_eaf_wide_nz<-cbind(Litter_eaf,euc_Litter_pcoaaxes)

Litter_eaf_wide_nz=cbind(Litter_eaf_wide_nz, meta_Litter)

colvec1 <- "#B1AF64"
shavec <- c(16, 17, 15)


figS2b <- ggplot(Litter_eaf_wide_nz,aes(x=Axis.1,y=Axis.2, shape = ecosystem))+ 
  geom_point(aes(color=treatment),size=6) + theme_bw() + theme(panel.grid = element_blank()) +
  xlab(bquote('PCoA Axis 1 (33.1%)')) + 
  ylab(bquote('PCoA Axis 2 (17.2%)')) + 
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent', size = 1.2)) + 
  theme(axis.text = element_text(colour = 'black', size = 16), axis.ticks = element_line(colour = 'black', size = 0.6), 
        legend.background = element_blank(), legend.box.background= element_blank(), legend.key = element_rect(fill = NA, color = NA),
        axis.title = element_text(size = 18), legend.key.size = unit(0.9, 'cm'), legend.text = element_text(size=14), legend.title=element_text(size=20),
        axis.ticks.x = element_line(size=0.8), axis.ticks.y = element_line(size=0.8), axis.ticks.length = unit(0.18, 'cm') ) + 
  scale_shape_manual(name = "Ecosystem", values = shavec) +  
  scale_color_manual(name = "Substrate", values=colvec1) 
print(figS2b)


euc_Litter_pcoaaxes_ex <- as.data.frame(euc_Litter_pcoascores[, 1:3])
euc_Litter_pcoaaxes_ex <- cbind(IDs = rownames(euc_Litter_pcoaaxes_ex), euc_Litter_pcoaaxes_ex)
rownames(euc_Litter_pcoaaxes_ex) <- NULL

cmin_Litter_pcoa <- read_csv(file.path(DATA_DIR, "respiration_and_mbc.csv"))%>%
  dplyr::rename(IDs = Sample)%>%
  inner_join(., euc_Litter_pcoaaxes_ex, by="IDs" )

# Spearman correlation between cumulative C mineralization and litter PCoA axis 1.
cor.test(cmin_Litter_pcoa$Cumm_C_min, cmin_Litter_pcoa$Axis.1, method = "spearman")

#Figure S2c
# Perform principal coordinate analysis (PCoA).
euc_Necromass_pcoa<-pcoa(euc_Necromass)
summary(euc_Necromass_pcoa)
euc_Necromass_pcoa$values
#PCoA 1 30.4%
#PCoA 2 19.0%
#PCoA 3 10.4% 
euc_Necromass_pcoascores<-euc_Necromass_pcoa$vectors
euc_Necromass_pcoaaxes<-euc_Necromass_pcoascores[,1:3]

Necromass_eaf <- eaf_wide_nz[rownames(meta_Necromass), , drop = FALSE]

Necromass_eaf_wide_nz<-cbind(Necromass_eaf,euc_Necromass_pcoaaxes)

Necromass_eaf_wide_nz=cbind(Necromass_eaf_wide_nz, meta_Necromass)

colvec1 <- "#DB9D85"
shavec <- c(16, 17, 15)


figS2c <- ggplot(Necromass_eaf_wide_nz,aes(x=Axis.1,y=Axis.2, shape = ecosystem))+ 
  geom_point(aes(color=treatment),size=6) + theme_bw() + theme(panel.grid = element_blank()) +
  xlab(bquote('PCoA Axis 1 (30.4%)')) + 
  ylab(bquote('PCoA Axis 2 (19.0%)')) + 
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent', size = 1.2)) + 
  theme(axis.text = element_text(colour = 'black', size = 16), axis.ticks = element_line(colour = 'black', size = 0.6), 
        legend.background = element_blank(), legend.box.background= element_blank(), legend.key = element_rect(fill = NA, color = NA),
        axis.title = element_text(size = 18), legend.key.size = unit(0.9, 'cm'), legend.text = element_text(size=14), legend.title=element_text(size=20),
        axis.ticks.x = element_line(size=0.8), axis.ticks.y = element_line(size=0.8), axis.ticks.length = unit(0.18, 'cm') ) + 
  scale_shape_manual(name = "Ecosystem", values = shavec) +  
  scale_color_manual(name = "Substrate", values=colvec1)
print(figS2c)



# Record package and R versions for reproducibility.
sessionInfo()
