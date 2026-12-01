# ============================================================
# Project: Carbon Acquisition Ecological Strategies (CAES)
# Study: NEON-CAES
#
# Manuscript: Carbon acquisition ecological strategies link
# microbial community composition to soil carbon cycling
#
# Journal: The ISME Journal
# Script author Author: Binu M. Tripathi
#
# Analysis: CAES classification and cross-ecosystem consistency
# across forest, prairie, and steppe soils.
#
# Outputs:
#   - Genus-level CAES assignments
#   - CAES ternary plots (Figure 3d-f)
#   - CAES relative abundance and community coverage estimates
#   - Permutation-based consistency analysis (Figure S3)
#   - Overall and strategy-specific consistency (Table S3)
#   - Taxa with non-switching CAES assignments (Table S4)
#   - Venn diagrams of shared CAES assignments (Figure S4)
#
# Input files:
#   unfract_taxonomy.csv
#   unfrac_nz_rel_abund.csv
#   unfrac_metadata.csv
#   genus.13C.new.shift.cal.csv
#
# Run from the repository root; input CSV files are in Data/.
# Package dependencies: see README_CAES.md.
# ============================================================

library(tidyverse)
library(forcats)
library(tidytext)

library(dplyr)
library(stringr)
library(tidyr)

library(scales)
library(ggtern)
library(ggplot2)

library(purrr)
library(irr)
library(eulerr)

library(indicspecies)
library(vegan)


tax <- read.csv("unfrac_taxonomy.csv", header = TRUE)


tax_all <- tax %>% separate(taxon, c("domain", "phylum", "class", "order", "family", "genus"),
                            sep = ".[a-z]__",  extra = "drop", fill = "right", remove = FALSE)

tax_all[,2:7] <- gsub("d__", "", gsub(".__", "", unlist(tax_all[,2:7])))

# Delete all cells containing 'uncultured' or 'unkown'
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

# Replace empty cells by 'NA'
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

# Fill missing ranks with numbered "unassigned <last_known_rank>_i"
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


summarySE <- function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                      conf.interval=.95, .drop=TRUE) {

  # New version of length which can handle NA's: if na.rm==T, don't count them
  length2 <- function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }

  # This does the summary. For each group's data frame, return a vector with
  # N, mean, and sd
  datac <- plyr::ddply(data, groupvars, .drop=.drop,
                 .fun = function(xx, col) {
                   c(N    = length2(xx[[col]], na.rm=na.rm),
                     mean = mean   (xx[[col]], na.rm=na.rm),
                     sd   = sd     (xx[[col]], na.rm=na.rm)
                   )
                 },
                 measurevar
  )

  # Rename the "mean" column
  datac <- plyr::rename(datac, c("mean" = measurevar))

  datac$se <- datac$sd / sqrt(datac$N)  # Calculate standard error of the mean

  # Confidence interval multiplier for standard error
  # Calculate t-statistic for confidence interval:
  # e.g., if conf.interval is .95, use .975 (above/below), and use df=N-1
  ciMult <- qt(conf.interval/2 + .5, datac$N-1)
  datac$ci <- datac$se * ciMult

  return(datac)
}

taxon <- read_csv("unfrac_rel_abund.csv",
                  col_types = cols(Sample = col_character(),
                                   .default = col_double())) %>%
  pivot_longer(-Sample, names_to="taxon", values_to="count")


meta <- read_csv("unfrac_metadata.csv")

composite <- inner_join(taxon, taxonomy, by="taxon") %>%
  group_by(Sample, genus, taxon) %>%#select taxon level (eg. phylum, class etc.)
  dplyr::summarise(count = sum(count), .groups="drop") %>%
  group_by(Sample) %>%
  dplyr::mutate(rel_abund = (count / sum(count))) %>%
  ungroup() %>%
  dplyr::select(-count) %>%
  inner_join(., meta, by="Sample")


keepers <- composite %>%
  group_by(ecosystem, taxon) %>%
  dplyr::summarise(
  mean_abund = mean(rel_abund, na.rm=TRUE),
    .groups = "drop"
  )

# Eligibility criteria for CAES evaluation
lod <- 0                     # Positive EAF threshold
min_reps <- 1                # Minimum positive-EAF tubes per substrate
min_substrates_required <- 3 # All three substrates required


################################################
###########Indicator Spp. Analysis###############
################################################


# Read in the data and select desired columns
dat <- read.csv("genus_13C_eaf.csv") %>%
  filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, treatment, ecosystem, tube, EAF) %>%
  filter(ecosystem == "Forest") %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      "13C DOC" = "DOC", "13C.DOC" = "DOC", "DOC" = "DOC",
      "13C necromass" = "Necromass", "13C.Necromass" = "Necromass", "Necromass" = "Necromass",
      "13C litter" = "Litter", "13C.Litter" = "Litter", "Litter" = "Litter",
      .default = treatment
    ),
    treatment = forcats::fct_relevel(treatment, "DOC", "Litter", "Necromass")
  )


# 1) Call detection at the treatment level for each taxon × ecosystem
#    A treatment is "detected" if >= min_reps tubes exceed LOD.
det_calls <- dat %>%
  group_by(taxon, ecosystem, treatment) %>%
  dplyr::summarise(
    reps_detected = n_distinct(tube[EAF > lod]),
    detected      = reps_detected >= min_reps,
    .groups = "drop"
  )

# 2) Count number of substrates detected per taxon × ecosystem
per_ecosys <- det_calls %>%
  group_by(taxon, ecosystem) %>%
  dplyr::summarise(n_treat_detected = sum(detected), .groups = "drop")

# 3) Retain taxa meeting the detection criterion in all three substrates
keep_taxa_ecosys <- per_ecosys %>%
  filter(n_treat_detected >= min_substrates_required) %>%
  dplyr::select(taxon, ecosystem)

dat_filtered <- dat %>%
  inner_join(keep_taxa_ecosys, by = c("taxon", "ecosystem"))

# Join taxonomy
dat.new <- inner_join(dat_filtered, taxonomy, by = c("taxon"))

# site x taxa matrix: rows = tubes (sites), cols = genera, values = EAF
mat_sites <- dat.new %>%
  dplyr::select(tube, treatment, genus, EAF) %>%
  group_by(tube, treatment, genus) %>%
  dplyr::summarise(EAF = mean(EAF, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(names_from = genus, values_from = EAF, values_fill = 0)

groups <- mat_sites$treatment
X <- as.data.frame(mat_sites %>% dplyr::select(-tube, -treatment))

# IndVal (generalized) with permutations
set.seed(1)

occ <- colSums(X > 0, na.rm = TRUE)          # number of sites with EAF>0 per genus
tot <- colSums(X, na.rm = TRUE)              # total EAF per genus
keep <- occ >= 3 & tot >= quantile(tot, 0.25)  # tune thresholds
Xf <- X[, keep, drop = FALSE]

iv_forest <- indicspecies::multipatt(
  Xf, groups, func = "IndVal.g",
  duleg = TRUE, max.order = 1,
  control = permute::how(nperm = 999)
)

iv_forest_sig <- summary(iv_forest)$sign


# Read in the data and select desired columns
dat <- read.csv("genus_13C_eaf.csv") %>%
  filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, treatment, ecosystem, tube, EAF) %>%
  filter(ecosystem == "Prairie") %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      "13C DOC" = "DOC", "13C.DOC" = "DOC", "DOC" = "DOC",
      "13C necromass" = "Necromass", "13C.Necromass" = "Necromass", "Necromass" = "Necromass",
      "13C litter" = "Litter", "13C.Litter" = "Litter", "Litter" = "Litter",
      .default = treatment
    ),
    treatment = forcats::fct_relevel(treatment, "DOC", "Litter", "Necromass")
  )

# 1) Call detection at the treatment level for each taxon × ecosystem
#    A treatment is "detected" if >= min_reps tubes exceed LOD.
det_calls <- dat %>%
  group_by(taxon, ecosystem, treatment) %>%
  dplyr::summarise(
    reps_detected = n_distinct(tube[EAF > lod]),
    detected      = reps_detected >= min_reps,
    .groups = "drop"
  )

# 2) Count number of substrates detected per taxon × ecosystem
per_ecosys <- det_calls %>%
  group_by(taxon, ecosystem) %>%
  dplyr::summarise(n_treat_detected = sum(detected), .groups = "drop")

# 3) Retain taxa meeting the detection criterion in all three substrates
keep_taxa_ecosys <- per_ecosys %>%
  filter(n_treat_detected >= min_substrates_required) %>%
  dplyr::select(taxon, ecosystem)

dat_filtered <- dat %>%
  inner_join(keep_taxa_ecosys, by = c("taxon", "ecosystem"))

# Join taxonomy
dat.new <- inner_join(dat_filtered, taxonomy, by = c("taxon"))

# site x taxa matrix: rows = tubes (sites), cols = genera, values = EAF
mat_sites <- dat.new %>%
  dplyr::select(tube, treatment, genus, EAF) %>%
  group_by(tube, treatment, genus) %>%
  dplyr::summarise(EAF = mean(EAF, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(names_from = genus, values_from = EAF, values_fill = 0)

groups <- mat_sites$treatment
X <- as.data.frame(mat_sites %>% dplyr::select(-tube, -treatment))

# IndVal (generalized) with permutations
set.seed(1)

occ <- colSums(X > 0, na.rm = TRUE)          # number of sites with EAF>0 per genus
tot <- colSums(X, na.rm = TRUE)              # total EAF per genus
keep <- occ >= 3 & tot >= quantile(tot, 0.25)  # tune thresholds
Xf <- X[, keep, drop = FALSE]

iv_prairie <- indicspecies::multipatt(
  X, groups, func = "IndVal.g",
  duleg = TRUE, max.order = 1,
  control = permute::how(nperm = 999)
)

iv_prairie_sig <- summary(iv_prairie)$sign


# Read in the data and select desired columns
# Read in the data and select desired columns
dat <- read.csv("genus_13C_eaf.csv") %>%
  filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, treatment, ecosystem, tube, EAF) %>%
  filter(ecosystem == "Steppe") %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      "13C DOC" = "DOC", "13C.DOC" = "DOC", "DOC" = "DOC",
      "13C necromass" = "Necromass", "13C.Necromass" = "Necromass", "Necromass" = "Necromass",
      "13C litter" = "Litter", "13C.Litter" = "Litter", "Litter" = "Litter",
      .default = treatment
    ),
    treatment = forcats::fct_relevel(treatment, "DOC", "Litter", "Necromass")
  )

# 1) Call detection at the treatment level for each taxon × ecosystem
#    A treatment is "detected" if >= min_reps tubes exceed LOD.
det_calls <- dat %>%
  group_by(taxon, ecosystem, treatment) %>%
  dplyr::summarise(
    reps_detected = n_distinct(tube[EAF > lod]),
    detected      = reps_detected >= min_reps,
    .groups = "drop"
  )

# 2) Count number of substrates detected per taxon × ecosystem
per_ecosys <- det_calls %>%
  group_by(taxon, ecosystem) %>%
  dplyr::summarise(n_treat_detected = sum(detected), .groups = "drop")

# 3) Retain taxa meeting the detection criterion in all three substrates
keep_taxa_ecosys <- per_ecosys %>%
  filter(n_treat_detected >= min_substrates_required) %>%
  dplyr::select(taxon, ecosystem)

dat_filtered <- dat %>%
  inner_join(keep_taxa_ecosys, by = c("taxon", "ecosystem"))


# Join taxonomy
dat.new <- inner_join(dat_filtered, taxonomy, by = c("taxon"))


# site x taxa matrix: rows = tubes (sites), cols = genera, values = EAF
mat_sites <- dat.new %>%
  dplyr::select(tube, treatment, genus, EAF) %>%
  group_by(tube, treatment, genus) %>%
  dplyr::summarise(EAF = mean(EAF, na.rm=TRUE), .groups="drop") %>%
  pivot_wider(names_from = genus, values_from = EAF, values_fill = 0)

groups <- mat_sites$treatment
X <- as.data.frame(mat_sites %>% dplyr::select(-tube, -treatment))

# IndVal (generalized) with permutations
set.seed(1)

occ <- colSums(X > 0, na.rm = TRUE)          # number of sites with EAF>0 per genus
tot <- colSums(X, na.rm = TRUE)              # total EAF per genus
keep <- occ >= 3 & tot >= quantile(tot, 0.25)  # tune thresholds
Xf <- X[, keep, drop = FALSE]


iv_steppe <- indicspecies::multipatt(
  X, groups, func = "IndVal.g",
  duleg = TRUE, max.order = 1,
  control = permute::how(nperm = 999)
)

iv_steppe_sig <- summary(iv_steppe)$sign


###################################################################################
########################## p_adj_BH, p ≤ 0.05 & q ≤ 0.10 ##########################
###################################################################################

iv_to_tbl <- function(iv, ecosystem) {
  # pull table directly from the model
  sig <- iv$sign
  if (is.null(sig) || nrow(sig) == 0) return(tibble::tibble())

  df <- sig %>%
    as.data.frame(stringsAsFactors = FALSE) %>%
    tibble::rownames_to_column("genus")

  # normalize p-value column name
  if (!"p.value" %in% names(df) && "p" %in% names(df)) {
    names(df)[names(df) == "p"] <- "p.value"
  }
  if (!"p.value" %in% names(df)) df$p.value <- NA_real_
  if (!"stat" %in% names(df))    df$stat    <- NA_real_

  # map indicated group from the model's levels via 'index'
  grp_levels <- levels(iv$cluster)              # c("DOC","Litter","Necromass")
  df$substrate_indicated <- grp_levels[df$index]

  out <- df %>%
    dplyr::transmute(
      genus,
      indval_stat = stat,
      p          = p.value,
      substrate_indicated,
      CAES = dplyr::recode(substrate_indicated,
                           DOC       = "Passive (DOC)",
                           Litter    = "Primary (Litter)",
                           Necromass = "Secondary (Necromass)"),
      ecosystem = ecosystem
    ) %>%
    dplyr::mutate(p_adj_BH = p.adjust(p, method = "BH"))

  out
}


# Extract ecosystem-specific indicator results
forest_tbl <- iv_to_tbl(iv_forest,  "Forest")
prairie_tbl<- iv_to_tbl(iv_prairie, "Prairie")
steppe_tbl <- iv_to_tbl(iv_steppe,  "Steppe")

indval_all <- bind_rows(forest_tbl, prairie_tbl, steppe_tbl)
readr::write_csv(indval_all, "indval_all_ecosystems.csv")

# Quick summary: how many significant indicators per CAES x ecosystem?
indval_all %>%
  filter(p_adj_BH <= 0.05) %>%
  dplyr::count(ecosystem, CAES) %>%
  arrange(ecosystem, CAES)


# qvalue is a Bioconductor package; install before running this script.
if (!requireNamespace("qvalue", quietly = TRUE)) {
  stop("Install qvalue using BiocManager::install('qvalue') before running.")
}

# safe q-value helper (handles NA/0/1/too-few p's; falls back to BH only if qvalue() fails)
safe_q <- function(pvec) {
  v <- pvec
  v <- pmin(pmax(v, .Machine$double.eps), 1 - .Machine$double.eps)  # clip to (0,1)
  ok <- is.finite(v) & !is.na(v)
  out <- rep(NA_real_, length(v))
  vv <- v[ok]

  if (length(vv) >= 5 && any(vv < 1) && any(vv > 0)) {
    qv <- tryCatch(qvalue::qvalue(vv, pi0.method = "bootstrap")$qvalues,
                   error = function(e) NULL, warning = function(w) NULL)
    if (!is.null(qv)) {
      out[ok] <- qv
    } else {
      out[ok] <- p.adjust(vv, method = "BH")  # fallback only if qvalue fails
    }
  } else {
    out[ok] <- p.adjust(vv, method = "BH")    # too few/degenerate p's → fallback
  }
  out
}

# ensure p columns exist
if (!"p" %in% names(indval_all)) indval_all$p <- NA_real_
if (!"p.value" %in% names(indval_all)) indval_all$`p.value` <- NA_real_

# Compute raw p-values and within-ecosystem q-values
indval_all <- indval_all %>%
  dplyr::mutate(p_raw = coalesce(p, `p.value`)) %>%
  group_by(ecosystem) %>%
  dplyr::mutate(q_storey = safe_q(p_raw)) %>%
  ungroup() %>%
  mutate(
    sig = (!is.na(p_raw) & p_raw <= 0.05) & (!is.na(q_storey) & q_storey <= 0.10),
    tier = if_else(sig, "q≤0.10 & p≤0.05", "none")
  )

# Summarize indicators meeting both p and q thresholds
indval_all %>% filter(sig) %>% dplyr::count(ecosystem, CAES) %>% arrange(ecosystem, CAES)

# save full table
readr::write_csv(indval_all, "indval_all_qonly.csv")


###################################################################################
#########Plotting Functional Groups Based on Frequency & IndVal####################
###################################################################################


# 1) IndVal-significant taxa in FOREST, keyed by (genus, CAES)
#    (Assumes `indval_all` has columns: ecosystem, genus, CAES, p or p.value, q_storey)
indval_forest_sig <- indval_all %>%
  dplyr::mutate(p_raw = dplyr::coalesce(p, `p.value`, p_raw)) %>%
  filter(ecosystem == "Forest",
         !is.na(p_raw), p_raw <= 0.05,
         !is.na(q_storey), q_storey <= 0.10) %>%
  transmute(genus, assigned_label = CAES, is_indval = TRUE)


indval_prairie_sig <- indval_all %>%
  dplyr::mutate(p_raw = dplyr::coalesce(p, `p.value`, p_raw)) %>%
  filter(ecosystem == "Prairie",
         !is.na(p_raw), p_raw <= 0.05,
         !is.na(q_storey), q_storey <= 0.10) %>%
  transmute(genus, assigned_label = CAES, is_indval = TRUE)

indval_steppe_sig <- indval_all %>%
  dplyr::mutate(p_raw = dplyr::coalesce(p, `p.value`, p_raw)) %>%
  filter(ecosystem == "Steppe",
         !is.na(p_raw), p_raw <= 0.05,
         !is.na(q_storey), q_storey <= 0.10) %>%
  transmute(genus, assigned_label = CAES, is_indval = TRUE)


######################################################################################################
######################################## Ternary Plot #############################################
######################################################################################################

# Read in the data and select desired columns
dat <- read.csv("genus_13C_eaf.csv") %>%
  filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, treatment, ecosystem, tube, EAF) %>%
  filter(ecosystem == "Forest") %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      "13C DOC" = "DOC", "13C.DOC" = "DOC", "DOC" = "DOC",
      "13C necromass" = "Necromass", "13C.Necromass" = "Necromass", "Necromass" = "Necromass",
      "13C litter" = "Litter", "13C.Litter" = "Litter", "Litter" = "Litter",
      .default = treatment
    ),
    treatment = forcats::fct_relevel(treatment, "DOC", "Litter", "Necromass")
  )

# 1) Call detection at the treatment level for each taxon × ecosystem
#    A treatment is "detected" if >= min_reps tubes exceed LOD.
det_calls <- dat %>%
  group_by(taxon, ecosystem, treatment) %>%
  dplyr::summarise(
    reps_detected = n_distinct(tube[EAF > lod]),
    detected      = reps_detected >= min_reps,
    .groups = "drop"
  )

# 2) Count number of substrates detected per taxon × ecosystem
per_ecosys <- det_calls %>%
  group_by(taxon, ecosystem) %>%
  dplyr::summarise(n_treat_detected = sum(detected), .groups = "drop")

# 3) Retain taxa meeting the detection criterion in all three substrates
keep_taxa_ecosys <- per_ecosys %>%
  filter(n_treat_detected >= min_substrates_required) %>%
  dplyr::select(taxon, ecosystem)

dat_filtered <- dat %>%
  inner_join(keep_taxa_ecosys, by = c("taxon", "ecosystem"))

# Join taxonomy
dat.new <- inner_join(dat_filtered, taxonomy, by = c("taxon"))

# Make genera and treatments numerical factors (ordered)
tmp <- dat.new %>%
  dplyr::mutate(
    genusID = as.integer(factor(genus)),
    treatmentID = as.integer(treatment)
  ) %>%
  dplyr::select(genus, EAF, genusID, treatment, treatmentID, IDs)

# Remove genera with zero EAF across all treatments and tubes
active_genus_ids <- tmp %>%
  group_by(genusID) %>%
  dplyr::summarise(nonzero = any(EAF > 0, na.rm = TRUE), .groups = "drop") %>%
  filter(nonzero) %>%
  pull(genusID)

tmp.filtered <- tmp %>% filter(genusID %in% active_genus_ids)

# Genus lookup
genus_lookup <- tmp.filtered %>% distinct(genusID, genus)

# Calculate percentage EAF values for all treatments for all genera
genus_probs_f <- tmp.filtered %>%
  group_by(genusID, treatmentID) %>%
  dplyr::summarise(mean_EAF = mean(EAF, na.rm = TRUE), .groups = "drop") %>%
  group_by(genusID) %>%
  dplyr::mutate(
    total_EAF = sum(mean_EAF, na.rm = TRUE),
    probability = if_else(total_EAF > 0, mean_EAF / total_EAF, 0),
    assigned_group = treatmentID[which.max(probability)]
  ) %>%
  ungroup() %>%
  left_join(genus_lookup, by = "genusID")

# Create facet groups for ordering facets in plot
genus_probs_f <- genus_probs_f %>%
  group_by(genusID) %>%
  dplyr::mutate(
    facet_group = treatmentID[which.max(probability)],
    max_prob = max(probability, na.rm = TRUE)
  ) %>%
  ungroup()

genus_probs_f <- genus_probs_f %>%
  dplyr::mutate(
    group_label = case_when(
      treatmentID == 1 ~ "Passive (DOC)",
      treatmentID == 2 ~ "Primary (Litter)",
      treatmentID == 3 ~ "Secondary (Necromass)"
    ),
    assigned_label = case_when(
      facet_group == 1 ~ "Passive (DOC)",
      facet_group == 2 ~ "Primary (Litter)",
      facet_group == 3 ~ "Secondary (Necromass)"
    ),
    fill_order = case_when(
      treatmentID == 1 ~ 1,  # Passive
      treatmentID == 2 ~ 2,  # Primary
      treatmentID == 3 ~ 3   # Secondary
    )
  ) %>%
  mutate(
    low_confidence = max_prob < 0.5,
    assigned_label = case_when(
      assigned_group == 1 ~ "Passive (DOC)",
      assigned_group == 2 ~ "Primary (Litter)",
      assigned_group == 3 ~ "Secondary (Necromass)"
    )
  )

ggplot(genus_probs_f, aes(
  x = probability,
  y = reorder_within(genus, max_prob, assigned_label),
  fill = fct_reorder(group_label, fill_order),
  alpha = !low_confidence
)) +
  scale_fill_manual(values = c("#6DBC86","#DB9D85","#B1AF64")) +
  geom_col(position = "stack", color = "black") +
  facet_wrap(~assigned_label, scales = "free_y") +
  labs(
    title = "Functional Group Assignment",
    subtitle = "Low-confidence genera (<50%) are faded",
    x = "Probability",
    y = "Genus",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 6),
    strip.text = element_text(size = 11),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    axis.ticks = element_line(color = "black")
  ) +
  scale_y_reordered() +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.3), guide = "none") +
  coord_cartesian(xlim = c(0, 1))


# Assign CAES using dominant substrate share or significant IndVal agreement
indval_f <- genus_probs_f %>%
  left_join(indval_forest_sig, by = c("genus", "assigned_label")) %>%
  dplyr::mutate(

    is_indval = case_when(
      is.na(is_indval) & low_confidence == FALSE ~ TRUE,  # fill NA -> TRUE when not low confidence
      TRUE ~ is_indval                                   # otherwise keep original
    )) %>%
  filter(is_indval == "TRUE")%>%
  dplyr::select(genus, assigned_label) %>%
  rename(CAES = assigned_label) %>%
  distinct()

# Read in the data and select desired columns
dat <- read.csv("genus_13C_eaf.csv") %>%
  filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, treatment, ecosystem, tube, EAF) %>%
  filter(ecosystem == "Prairie") %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      "13C DOC" = "DOC", "13C.DOC" = "DOC", "DOC" = "DOC",
      "13C necromass" = "Necromass", "13C.Necromass" = "Necromass", "Necromass" = "Necromass",
      "13C litter" = "Litter", "13C.Litter" = "Litter", "Litter" = "Litter",
      .default = treatment
    ),
    treatment = forcats::fct_relevel(treatment, "DOC", "Litter", "Necromass")
  )

# 1) Call detection at the treatment level for each taxon × ecosystem
#    A treatment is "detected" if >= min_reps tubes exceed LOD.
det_calls <- dat %>%
  group_by(taxon, ecosystem, treatment) %>%
  dplyr::summarise(
    reps_detected = n_distinct(tube[EAF > lod]),
    detected      = reps_detected >= min_reps,
    .groups = "drop"
  )

# 2) Count number of substrates detected per taxon × ecosystem
per_ecosys <- det_calls %>%
  group_by(taxon, ecosystem) %>%
  dplyr::summarise(n_treat_detected = sum(detected), .groups = "drop")

# 3) Retain taxa meeting the detection criterion in all three substrates
keep_taxa_ecosys <- per_ecosys %>%
  filter(n_treat_detected >= min_substrates_required) %>%
  dplyr::select(taxon, ecosystem)

dat_filtered <- dat %>%
  inner_join(keep_taxa_ecosys, by = c("taxon", "ecosystem"))

# Join taxonomy
dat.new <- inner_join(dat_filtered, taxonomy, by = c("taxon"))

# Make genera and treatments numerical factors (ordered)
tmp <- dat.new %>%
  dplyr::mutate(
    genusID = as.integer(factor(genus)),
    treatmentID = as.integer(treatment)
  ) %>%
  dplyr::select(genus, EAF, genusID, treatment, treatmentID, IDs)

# Remove genera with zero EAF across all treatments and tubes
active_genus_ids <- tmp %>%
  group_by(genusID) %>%
  dplyr::summarise(nonzero = any(EAF > 0, na.rm = TRUE), .groups = "drop") %>%
  filter(nonzero) %>%
  pull(genusID)

tmp.filtered <- tmp %>% filter(genusID %in% active_genus_ids)

# Genus lookup
genus_lookup <- tmp.filtered %>% distinct(genusID, genus)

# Calculate percentage EAF values for all treatments for all genera
genus_probs_p <- tmp.filtered %>%
  group_by(genusID, treatmentID) %>%
  dplyr::summarise(mean_EAF = mean(EAF, na.rm = TRUE), .groups = "drop") %>%
  group_by(genusID) %>%
  dplyr::mutate(
    total_EAF = sum(mean_EAF, na.rm = TRUE),
    probability = if_else(total_EAF > 0, mean_EAF / total_EAF, 0),
    assigned_group = treatmentID[which.max(probability)]
  ) %>%
  ungroup() %>%
  left_join(genus_lookup, by = "genusID")

# Create facet groups for ordering facets in plot
genus_probs_p <- genus_probs_p %>%
  group_by(genusID) %>%
  dplyr::mutate(
    facet_group = treatmentID[which.max(probability)],
    max_prob = max(probability, na.rm = TRUE)
  ) %>%
  ungroup()

genus_probs_p <- genus_probs_p %>%
  dplyr::mutate(
    group_label = case_when(
      treatmentID == 1 ~ "Passive (DOC)",
      treatmentID == 2 ~ "Primary (Litter)",
      treatmentID == 3 ~ "Secondary (Necromass)"
    ),
    assigned_label = case_when(
      facet_group == 1 ~ "Passive (DOC)",
      facet_group == 2 ~ "Primary (Litter)",
      facet_group == 3 ~ "Secondary (Necromass)"
    ),
    fill_order = case_when(
      treatmentID == 1 ~ 1,  # Passive
      treatmentID == 2 ~ 2,  # Primary
      treatmentID == 3 ~ 3   # Secondary
    )
  ) %>%
  mutate(
    low_confidence = max_prob < 0.5,
    assigned_label = case_when(
      assigned_group == 1 ~ "Passive (DOC)",
      assigned_group == 2 ~ "Primary (Litter)",
      assigned_group == 3 ~ "Secondary (Necromass)"
    )
  )

ggplot(genus_probs_p, aes(
  x = probability,
  y = reorder_within(genus, max_prob, assigned_label),
  fill = fct_reorder(group_label, fill_order),
  alpha = !low_confidence
)) +
  scale_fill_manual(values = c("#6DBC86","#DB9D85","#B1AF64")) +
  geom_col(position = "stack", color = "black") +
  facet_wrap(~assigned_label, scales = "free_y") +
  labs(
    title = "Functional Group Assignment",
    subtitle = "Low-confidence genera (<50%) are faded",
    x = "Probability",
    y = "Genus",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 6),
    strip.text = element_text(size = 11),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    axis.ticks = element_line(color = "black")
  ) +
  scale_y_reordered() +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.3), guide = "none") +
  coord_cartesian(xlim = c(0, 1))


# Assign CAES using dominant substrate share or significant IndVal agreement
indval_p <- genus_probs_p %>%
  left_join(indval_prairie_sig, by = c("genus", "assigned_label")) %>%
  dplyr::mutate(

    is_indval = case_when(
      is.na(is_indval) & low_confidence == FALSE ~ TRUE,  # fill NA -> TRUE when not low confidence
      TRUE ~ is_indval                                   # otherwise keep original
    )) %>%
  filter(is_indval == "TRUE")%>%
  dplyr::select(genus, assigned_label) %>%
  rename(CAES = assigned_label) %>%
  distinct()


# Read in the data and select desired columns
dat <- read.csv("genus_13C_eaf.csv") %>%
  filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, treatment, ecosystem, tube, EAF) %>%
  filter(ecosystem == "Steppe") %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      "13C DOC" = "DOC", "13C.DOC" = "DOC", "DOC" = "DOC",
      "13C necromass" = "Necromass", "13C.Necromass" = "Necromass", "Necromass" = "Necromass",
      "13C litter" = "Litter", "13C.Litter" = "Litter", "Litter" = "Litter",
      .default = treatment
    ),
    treatment = forcats::fct_relevel(treatment, "DOC", "Litter", "Necromass")
  )

# 1) Call detection at the treatment level for each taxon × ecosystem
#    A treatment is "detected" if >= min_reps tubes exceed LOD.
det_calls <- dat %>%
  group_by(taxon, ecosystem, treatment) %>%
  dplyr::summarise(
    reps_detected = n_distinct(tube[EAF > lod]),
    detected      = reps_detected >= min_reps,
    .groups = "drop"
  )

# 2) Count number of substrates detected per taxon × ecosystem
per_ecosys <- det_calls %>%
  group_by(taxon, ecosystem) %>%
  dplyr::summarise(n_treat_detected = sum(detected), .groups = "drop")

# 3) Retain taxa meeting the detection criterion in all three substrates
keep_taxa_ecosys <- per_ecosys %>%
  filter(n_treat_detected >= min_substrates_required) %>%
  dplyr::select(taxon, ecosystem)

dat_filtered <- dat %>%
  inner_join(keep_taxa_ecosys, by = c("taxon", "ecosystem"))

# Join taxonomy
dat.new <- inner_join(dat_filtered, taxonomy, by = c("taxon"))

# Make genera and treatments numerical factors (ordered)
tmp <- dat.new %>%
  dplyr::mutate(
    genusID = as.integer(factor(genus)),
    treatmentID = as.integer(treatment)
  ) %>%
  dplyr::select(genus, EAF, genusID, treatment, treatmentID, IDs)

# Remove genera with zero EAF across all treatments and tubes
active_genus_ids <- tmp %>%
  group_by(genusID) %>%
  dplyr::summarise(nonzero = any(EAF > 0, na.rm = TRUE), .groups = "drop") %>%
  filter(nonzero) %>%
  pull(genusID)

tmp.filtered <- tmp %>% filter(genusID %in% active_genus_ids)

# Genus lookup
genus_lookup <- tmp.filtered %>% distinct(genusID, genus)

# Calculate percentage EAF values for all treatments for all genera
genus_probs_s <- tmp.filtered %>%
  group_by(genusID, treatmentID) %>%
  dplyr::summarise(mean_EAF = mean(EAF, na.rm = TRUE), .groups = "drop") %>%
  group_by(genusID) %>%
  dplyr::mutate(
    total_EAF = sum(mean_EAF, na.rm = TRUE),
    probability = if_else(total_EAF > 0, mean_EAF / total_EAF, 0),
    assigned_group = treatmentID[which.max(probability)]
  ) %>%
  ungroup() %>%
  left_join(genus_lookup, by = "genusID")

# Create facet groups for ordering facets in plot
genus_probs_s <- genus_probs_s %>%
  group_by(genusID) %>%
  dplyr::mutate(
    facet_group = treatmentID[which.max(probability)],
    max_prob = max(probability, na.rm = TRUE)
  ) %>%
  ungroup()

genus_probs_s <- genus_probs_s %>%
  dplyr::mutate(
    group_label = case_when(
      treatmentID == 1 ~ "Passive (DOC)",
      treatmentID == 2 ~ "Primary (Litter)",
      treatmentID == 3 ~ "Secondary (Necromass)"
    ),
    assigned_label = case_when(
      facet_group == 1 ~ "Passive (DOC)",
      facet_group == 2 ~ "Primary (Litter)",
      facet_group == 3 ~ "Secondary (Necromass)"
    ),
    fill_order = case_when(
      treatmentID == 1 ~ 1,  # Passive
      treatmentID == 2 ~ 2,  # Primary
      treatmentID == 3 ~ 3   # Secondary
    )
  ) %>%
  mutate(
    low_confidence = max_prob < 0.5,
    assigned_label = case_when(
      assigned_group == 1 ~ "Passive (DOC)",
      assigned_group == 2 ~ "Primary (Litter)",
      assigned_group == 3 ~ "Secondary (Necromass)"
    )
  )

ggplot(genus_probs_s, aes(
  x = probability,
  y = reorder_within(genus, max_prob, assigned_label),
  fill = fct_reorder(group_label, fill_order),
  alpha = !low_confidence
)) +
  scale_fill_manual(values = c("#6DBC86","#DB9D85","#B1AF64")) +
  geom_col(position = "stack", color = "black") +
  facet_wrap(~assigned_label, scales = "free_y") +
  labs(
    title = "Functional Group Assignment",
    subtitle = "Low-confidence genera (<50%) are faded",
    x = "Probability",
    y = "Genus",
    fill = "Group"
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 6),
    strip.text = element_text(size = 11),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    axis.ticks = element_line(color = "black")
  ) +
  scale_y_reordered() +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.3), guide = "none") +
  coord_cartesian(xlim = c(0, 1))


# Assign CAES using dominant substrate share or significant IndVal agreement
indval_s <- genus_probs_s %>%
  left_join(indval_steppe_sig, by = c("genus", "assigned_label")) %>%
  dplyr::mutate(

    is_indval = case_when(
      is.na(is_indval) & low_confidence == FALSE ~ TRUE,  # fill NA -> TRUE when not low confidence
      TRUE ~ is_indval                                   # otherwise keep original
    )) %>%
  filter(is_indval == "TRUE")%>%
  dplyr::select(genus, assigned_label) %>%
  rename(CAES = assigned_label) %>%
  distinct()


dat_all <- read.csv("genus_13C_eaf.csv") %>%
  filter(taxon != "thermoanaerobacterium", taxon !="halobacterium")%>%
  filter(domain %in% c("d__Bacteria", "d__Fungi"))%>%
  dplyr::select(IDs, taxon, treatment, ecosystem, tube, EAF) %>%
  dplyr::mutate(
    treatment = dplyr::recode(
      treatment,
      "13C DOC"="DOC","13C.DOC"="DOC","DOC"="DOC",
      "13C necromass"="Necromass","13C.Necromass"="Necromass","Necromass"="Necromass",
      "13C litter"="Litter","13C.Litter"="Litter","Litter"="Litter",
      .default = treatment
    ),
    treatment = forcats::fct_relevel(treatment, "DOC","Litter","Necromass")
  )

# 1) Call detection at the treatment level for each taxon × ecosystem
#    A treatment is "detected" if >= min_reps tubes exceed LOD.
det_calls <- dat_all %>%
  group_by(taxon, ecosystem, treatment) %>%
  dplyr::summarise(
    reps_detected = n_distinct(tube[EAF > lod]),
    detected      = reps_detected >= min_reps,
    .groups = "drop"
  )

# 2) Count number of substrates detected per taxon × ecosystem
per_ecosys <- det_calls %>%
  group_by(taxon, ecosystem) %>%
  dplyr::summarise(n_treat_detected = sum(detected), .groups = "drop")

# 3) Retain taxa meeting the detection criterion in all three substrates
keep_taxa_ecosys <- per_ecosys %>%
  filter(n_treat_detected >= min_substrates_required) %>%
  dplyr::select(taxon, ecosystem)

dat_all_filtered <- dat_all %>%
  inner_join(keep_taxa_ecosys, by = c("taxon", "ecosystem"))%>%
  inner_join(keepers, by = c("taxon", "ecosystem"))

# Join taxonomy
dat_all.new <- inner_join(dat_all_filtered, taxonomy, by = "taxon")

# ---------- Mean EAF per genus *per ecosystem* (for bubble size) ----------
mean_eaf_by_genus_ecosys <- dat_all.new %>%
  group_by(ecosystem, genus) %>%
  dplyr::summarise(mean_EAF = mean(EAF, na.rm = TRUE), .groups = "drop")

mean_abund_by_genus_ecosys <- dat_all.new %>%
  dplyr::select(ecosystem, genus, mean_abund)%>%
  unique()

# ---------- Ternary coordinates per ecosystem ----------
mat_sites_tp_all <- dat_all.new %>%
  dplyr::select(ecosystem, treatment, genus, EAF) %>%
  group_by(ecosystem, treatment, genus) %>%
  dplyr::summarise(EAF = mean(EAF, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = EAF, values_fill = 0) %>%
  dplyr::mutate(total = DOC + Litter + Necromass) %>%
  filter(total > 0) %>%
  dplyr::mutate(across(c(DOC, Litter, Necromass), ~ . / total)) %>%
  dplyr::select(-total) %>%
  left_join(mean_eaf_by_genus_ecosys, by = c("ecosystem","genus"))%>%
  left_join(mean_abund_by_genus_ecosys, by = c("ecosystem","genus"))


#Figure 3d
mat_sites_tp_f <- mat_sites_tp_all %>%
  left_join(indval_f %>% dplyr::select(genus, CAES), by = "genus") %>%
  dplyr::mutate(CAES = tidyr::replace_na(CAES, "Other"))%>%
  filter(ecosystem == "Forest")


# Plot aesthetics
core_shapes <- c("Primary (Litter)"=16, "Secondary (Necromass)"=16, "Passive (DOC)"=16, "Other"=21)
core_colors <- c("Primary (Litter)"="#B1AF64", "Secondary (Necromass)"="#DB9D85",
                 "Passive (DOC)"="#6DBC86", "Other"="grey70")
core_alphas <- c("Primary (Litter)"=0.8, "Secondary (Necromass)"=0.8,
                 "Passive (DOC)"=0.8, "Other"=0.8)

# Ternary plot theme
theme_ternary_clean <- function() {
  theme_bw() +
    theme(
      tern.panel.grid.major = element_line(color = scales::alpha("gray70", 0.3), linewidth = 0.2),
      tern.panel.background = element_rect(fill = "white", color = NA),
      tern.axis.title.T = element_blank(),
      tern.axis.title.L = element_blank(),
      tern.axis.title.R = element_blank(),
      tern.axis.arrow.show = TRUE,
      tern.axis.arrow.T = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.L = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.R = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.text.T = element_text(color = "black", size = 12, face = "bold"),
      tern.axis.arrow.text.L = element_text(color = "black", size = 12, face = "bold"),
      tern.axis.arrow.text.R = element_text(color = "black", size = 12, face = "bold"),
      legend.background = element_rect(fill = "white", color = NA),
      legend.box.background = element_blank(),
      legend.key = element_rect(fill = "white", color = NA)
    )
}

size_limits <- range(mat_sites_tp_all$mean_EAF, na.rm = TRUE)
size_breaks <- pretty(mat_sites_tp_all$mean_EAF, n = 4)


# --- Ternary plot with size ~ mean_EAF ---

ternary <- ggtern(data = mat_sites_tp_f,
                  aes(x = DOC, y = Litter, z = Necromass)) +
  geom_point(aes(color = CAES, shape = CAES, alpha = CAES, size = mean_EAF)) +
  scale_color_manual(values = core_colors, drop = FALSE) +
  scale_shape_manual(values = core_shapes, drop = FALSE) +
  scale_alpha_manual(values = core_alphas, drop = FALSE) +
  # Area-based sizing proportional to mean EAF
  scale_size_area(name = "Mean EAF", max_size = 8, breaks = size_breaks, limits = size_limits) +
  labs(x = "DOC", y = "Litter", z = "Necromass",
       color = "CAES", shape = "CAES", alpha = "CAES") +
  guides(color = guide_legend(order = 1),
         shape = guide_legend(order = 1),
         alpha = guide_legend(order = 1),
         size  = guide_legend(order = 0)) +
  theme_ternary_clean()

print(ternary)


#Figure 3e
mat_sites_tp_p <- mat_sites_tp_all %>%
  left_join(indval_p %>% dplyr::select(genus, CAES), by = "genus") %>%
  dplyr::mutate(CAES = tidyr::replace_na(CAES, "Other"))%>%
  filter(ecosystem == "Prairie")


# Plot aesthetics
core_shapes <- c("Primary (Litter)"=16, "Secondary (Necromass)"=16, "Passive (DOC)"=16, "Other"=21)
core_colors <- c("Primary (Litter)"="#B1AF64", "Secondary (Necromass)"="#DB9D85",
                 "Passive (DOC)"="#6DBC86", "Other"="grey70")
core_alphas <- c("Primary (Litter)"=0.8, "Secondary (Necromass)"=0.8,
                 "Passive (DOC)"=0.8, "Other"=0.8)

# Ternary plot theme
theme_ternary_clean <- function() {
  theme_bw() +
    theme(
      tern.panel.grid.major = element_line(color = scales::alpha("gray70", 0.3), linewidth = 0.2),
      tern.panel.background = element_rect(fill = "white", color = NA),
      tern.axis.title.T = element_blank(),
      tern.axis.title.L = element_blank(),
      tern.axis.title.R = element_blank(),
      tern.axis.arrow.show = TRUE,
      tern.axis.arrow.T = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.L = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.R = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.text.T = element_text(color = "black", size = 12, face = "bold"),
      tern.axis.arrow.text.L = element_text(color = "black", size = 12, face = "bold"),
      tern.axis.arrow.text.R = element_text(color = "black", size = 12, face = "bold"),
      legend.background = element_rect(fill = "white", color = NA),
      legend.box.background = element_blank(),
      legend.key = element_rect(fill = "white", color = NA)
    )
}

size_limits <- range(mat_sites_tp_all$mean_EAF, na.rm = TRUE)
size_breaks <- pretty(mat_sites_tp_all$mean_EAF, n = 4)


# --- Ternary plot with size ~ mean_EAF ---

ternary <- ggtern(data = mat_sites_tp_p,
                  aes(x = DOC, y = Litter, z = Necromass)) +
  geom_point(aes(color = CAES, shape = CAES, alpha = CAES, size = mean_EAF)) +
  scale_color_manual(values = core_colors, drop = FALSE) +
  scale_shape_manual(values = core_shapes, drop = FALSE) +
  scale_alpha_manual(values = core_alphas, drop = FALSE) +
  # Area-based sizing proportional to mean EAF
  scale_size_area(name = "Mean EAF", max_size = 8, breaks = size_breaks, limits = size_limits) +
  labs(x = "DOC", y = "Litter", z = "Necromass",
       color = "CAES", shape = "CAES", alpha = "CAES") +
  guides(color = guide_legend(order = 1),
         shape = guide_legend(order = 1),
         alpha = guide_legend(order = 1),
         size  = guide_legend(order = 0)) +
  theme_ternary_clean()

print(ternary)


#Figure 3f
mat_sites_tp_s <- mat_sites_tp_all %>%
  left_join(indval_s %>% dplyr::select(genus, CAES), by = "genus") %>%
  dplyr::mutate(CAES = tidyr::replace_na(CAES, "Other"))%>%
  filter(ecosystem == "Steppe")


# Plot aesthetics
core_shapes <- c("Primary (Litter)"=16, "Secondary (Necromass)"=16, "Passive (DOC)"=16, "Other"=21)
core_colors <- c("Primary (Litter)"="#B1AF64", "Secondary (Necromass)"="#DB9D85",
                 "Passive (DOC)"="#6DBC86", "Other"="grey70")
core_alphas <- c("Primary (Litter)"=0.8, "Secondary (Necromass)"=0.8,
                 "Passive (DOC)"=0.8, "Other"=0.8)

# Ternary plot theme
theme_ternary_clean <- function() {
  theme_bw() +
    theme(
      tern.panel.grid.major = element_line(color = scales::alpha("gray70", 0.3), linewidth = 0.2),
      tern.panel.background = element_rect(fill = "white", color = NA),
      tern.axis.title.T = element_blank(),
      tern.axis.title.L = element_blank(),
      tern.axis.title.R = element_blank(),
      tern.axis.arrow.show = TRUE,
      tern.axis.arrow.T = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.L = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.R = element_line(color = "black", linewidth = 1.2),
      tern.axis.arrow.text.T = element_text(color = "black", size = 12, face = "bold"),
      tern.axis.arrow.text.L = element_text(color = "black", size = 12, face = "bold"),
      tern.axis.arrow.text.R = element_text(color = "black", size = 12, face = "bold"),
      legend.background = element_rect(fill = "white", color = NA),
      legend.box.background = element_blank(),
      legend.key = element_rect(fill = "white", color = NA)
    )
}

size_limits <- range(mat_sites_tp_all$mean_EAF, na.rm = TRUE)
size_breaks <- pretty(mat_sites_tp_all$mean_EAF, n = 4)


# --- Ternary plot with size ~ mean_EAF ---

ternary <- ggtern(data = mat_sites_tp_s,
                  aes(x = DOC, y = Litter, z = Necromass)) +
  geom_point(aes(color = CAES, shape = CAES, alpha = CAES, size = mean_EAF)) +
  scale_color_manual(values = core_colors, drop = FALSE) +
  scale_shape_manual(values = core_shapes, drop = FALSE) +
  scale_alpha_manual(values = core_alphas, drop = FALSE) +
  # Area-based sizing proportional to mean EAF
  scale_size_area(name = "Mean EAF", max_size = 8, breaks = size_breaks, limits = size_limits) +
  labs(x = "DOC", y = "Litter", z = "Necromass",
       color = "CAES", shape = "CAES", alpha = "CAES") +
  guides(color = guide_legend(order = 1),
         shape = guide_legend(order = 1),
         alpha = guide_legend(order = 1),
         size  = guide_legend(order = 0)) +
  theme_ternary_clean()

print(ternary)

#################################################################################################
forest.fg <- indval_f%>%
  dplyr::mutate(ecosystem = "Forest")


prairie.fg <- indval_p%>%
  dplyr::mutate(ecosystem = "Prairie")


steppe.fg <- indval_s%>%
  dplyr::mutate(ecosystem = "Steppe")


df <- rbind(steppe.fg, prairie.fg, forest.fg)

write_csv(df, "stability.csv")


# ===============================================================
# Fraction of TOTAL unfractionated community represented by taxa
# detected in all three substrate treatments
# ===============================================================
unfrac_meta <- read.csv("unfrac_metadata.csv") %>%
  dplyr::rename(IDs = Sample)

taxon_count <- read.csv("unfrac_rel_abund.csv")%>%
  pivot_longer(-Sample, names_to="taxon", values_to="count")%>%
  dplyr::group_by(Sample)%>%
  dplyr::rename(IDs = Sample)

genus_caes_forest <- mat_sites_tp_all %>%
  left_join(indval_f %>% dplyr::select(genus, CAES), by = "genus") %>%
  dplyr::mutate(CAES = tidyr::replace_na(CAES, "Other"))%>%
  filter(ecosystem == "Forest")%>%
  dplyr::select(genus, CAES)

genus_caes_prairie <- mat_sites_tp_all %>%
  left_join(indval_p %>% dplyr::select(genus, CAES), by = "genus") %>%
  dplyr::mutate(CAES = tidyr::replace_na(CAES, "Other"))%>%
  filter(ecosystem == "Prairie")%>%
  dplyr::select(genus, CAES)

genus_caes_steppe <- mat_sites_tp_all %>%
  left_join(indval_s %>% dplyr::select(genus, CAES), by = "genus") %>%
  dplyr::mutate(CAES = tidyr::replace_na(CAES, "Other"))%>%
  filter(ecosystem == "Steppe")%>%
  dplyr::select(genus, CAES)


# Combine ecosystem-specific genus CAES assignments
caes_assign_all <- dplyr::bind_rows(
  genus_caes_forest %>%
    dplyr::mutate(ecosystem = "Forest"),
  genus_caes_prairie %>%
    dplyr::mutate(ecosystem = "Prairie"),
  genus_caes_steppe %>%
    dplyr::mutate(ecosystem = "Steppe")
) %>%
  dplyr::distinct(genus, ecosystem, CAES)


# ===============================================================
# Build a per-taxon table for the full unfractionated community
# (substrate-amended N samples only; bacteria and fungi only),
# with within-domain relative abundance and CAES category
# ===============================================================
community_dom <- taxon_count %>%
  dplyr::filter(grepl("^N", IDs)) %>%
  left_join(taxonomy %>% dplyr::select(taxon, genus, domain), by = "taxon") %>%
  dplyr::filter(domain %in% c("Bacteria", "Fungi")) %>%
  left_join(unfrac_meta %>% dplyr::select(IDs, ecosystem, treatment), by = "IDs") %>%
  dplyr::filter(treatment != "Control") %>%
  dplyr::group_by(IDs, domain) %>%
  dplyr::mutate(rel_within = count / sum(count)) %>%        # sums to 1 per domain per sample
  dplyr::ungroup() %>%
  dplyr::left_join(keep_taxa_ecosys %>% dplyr::mutate(detected_all_three = TRUE),
            by = c("taxon", "ecosystem")) %>%
  dplyr::mutate(detected_all_three = tidyr::replace_na(detected_all_three, FALSE)) %>%
  dplyr::left_join(caes_assign_all, by = c("genus", "ecosystem")) %>%
  dplyr::mutate(CAES_final = dplyr::case_when(
    !detected_all_three ~ "Excluded",
    is.na(CAES)         ~ "Other",
    TRUE                ~ as.character(CAES)))

# (b) Bacteria and fungi reported separately
caes_sample_domain <- community_dom %>%
  dplyr::group_by(IDs, ecosystem, domain, CAES_final) %>%
  dplyr::summarise(rel = sum(rel_within), .groups = "drop")

caes_sample_domain_complete <- caes_sample_domain %>%
  tidyr::complete(tidyr::nesting(IDs, ecosystem, domain),
    CAES_final = c("Excluded","Other","Passive (DOC)","Primary (Litter)","Secondary (Necromass)"),
    fill = list(rel = 0)
  )

caes_by_domain <- caes_sample_domain_complete %>%
  dplyr::group_by(ecosystem, domain, CAES_final) %>%
  dplyr::summarise(N = dplyr::n(),
    percent = 100 * mean(rel),
    se = 100 * sd(rel) / sqrt(N),
    .groups = "drop"
  )

# Equal-weight combined value (each domain contributes 50%)
caes_equal_by_sample <- caes_sample_domain_complete %>%
  tidyr::pivot_wider(
    names_from = domain,
    values_from = rel,
    values_fill = 0
  ) %>%
  dplyr::mutate(
    rel_equal = 0.5 * Bacteria + 0.5 * Fungi
  )

caes_equal <- caes_equal_by_sample %>%
  dplyr::group_by(
    ecosystem, CAES_final
  ) %>%
  dplyr::summarise(
    N = dplyr::n(),
    percent = 100 * mean(rel_equal),
    se = 100 * sd(rel_equal) / sqrt(N),
    .groups = "drop"
  )

print(caes_equal, n = Inf)

# Calculate the percentages of the total microbial community
# evaluated for CAES and assigned to CAES, as reported in the manuscript.

caes_coverage_summary <- caes_equal %>%
  dplyr::group_by(ecosystem) %>%
  dplyr::summarise(
    percent_evaluated = 100 - sum(percent[CAES_final == "Excluded"]),
    percent_assigned = sum(percent[CAES_final %in% c(
      "Passive (DOC)", "Primary (Litter)", "Secondary (Necromass)"
    )]),
    .groups = "drop"
  )

# Expected results (rounded percentages):
# Ecosystem    Evaluated    Assigned
# Forest          53           39
# Prairie         67           59
# Steppe          80           42

print(caes_coverage_summary)

# 1. Within-domain relative abundance across the FULL community (N samples, bacteria + fungi only)
rel_domain <- taxon_count %>%
  dplyr::ungroup() %>%
  dplyr::filter(grepl("^N", IDs)) %>%
  dplyr::left_join(taxonomy %>% dplyr::select(taxon, domain), by = "taxon") %>%
  dplyr::filter(domain %in% c("Bacteria", "Fungi")) %>%
  dplyr::group_by(IDs, domain) %>%
  dplyr::mutate(rel_within = count / sum(count)) %>%     # each domain sums to 1 per sample
  dplyr::ungroup() %>%
  dplyr::select(IDs, taxon, domain, rel_within)

# 2. Subset proportions for one ecosystem
caes_subset <- function(eco, genus_caes) {
  dat_all.new %>%
    dplyr::filter(ecosystem == eco) %>%
    dplyr::distinct(IDs, taxon, genus) %>%               # subset taxa (one row per sample x taxon)
    dplyr::inner_join(rel_domain, by = c("IDs", "taxon")) %>%
    dplyr::inner_join(genus_caes, by = "genus") %>%
    dplyr::group_by(IDs, domain, CAES) %>%
    dplyr::summarise(rel = sum(rel_within), .groups = "drop") %>%
    tidyr::complete(IDs, domain, CAES, fill = list(rel = 0)) %>%   # zero-fill missing domain x CAES
    dplyr::group_by(IDs, CAES) %>%
    dplyr::summarise(rel = mean(rel), .groups = "drop") %>%        # equal weighting of domains
    dplyr::group_by(IDs) %>%
    dplyr::mutate(sum_rel_abund = rel / sum(rel)) %>%              # rescale to the subset
    dplyr::ungroup() %>%
    dplyr::select(CAES, sum_rel_abund)
}

CAES_sum_rel_abund_forest  <- caes_subset("Forest",  genus_caes_forest)
CAES_sum_rel_abund_prairie <- caes_subset("Prairie", genus_caes_prairie)
CAES_sum_rel_abund_steppe  <- caes_subset("Steppe",  genus_caes_steppe)


# Calculate the relative abundance of each CAES group within the
# microbial community evaluated for CAES in each ecosystem,
# as reported in the manuscript.

# Expected results (rounded percentages of the evaluated community):
# Ecosystem   Passive   Primary   Secondary   Total assigned
# Forest         20        12         42            74
# Prairie        11        27         50            88
# Steppe         19        11         23            52

CAES_sum_rel_abund_forest  %>% summarySE(measurevar = "sum_rel_abund", groupvars = "CAES")
CAES_sum_rel_abund_prairie %>% summarySE(measurevar = "sum_rel_abund", groupvars = "CAES")
CAES_sum_rel_abund_steppe  %>% summarySE(measurevar = "sum_rel_abund", groupvars = "CAES")


# keep one row per (genus, ecosystem)
df1 <- df %>% distinct(genus, ecosystem, CAES)

# Set CAES order
caes_levels <- c("Passive (DOC)", "Primary (Litter)", "Secondary (Necromass)")
df1 <- df1 %>% mutate(CAES = factor(CAES, levels = caes_levels))

# wide table: one column per ecosystem with CAES labels
by_caes <- df1 %>% tidyr::pivot_wider(names_from = ecosystem, values_from = CAES)


pair_perm_test <- function(wide, e1, e2, B = 9999, seed = 1) {
  stopifnot(all(c(e1, e2) %in% names(wide)))
  set.seed(seed)

  # Only genera observed in BOTH ecosystems
  w <- wide %>% dplyr::filter(!is.na(.data[[e1]]), !is.na(.data[[e2]]))

  if (nrow(w) == 0) {
    return(list(
      summary = tibble::tibble(pair = paste(e1, e2, sep="-"),
                               obs = NA_real_, p = NA_real_, p_mc = NA_real_, lo = NA_real_, hi = NA_real_,
                               n_shared = 0),
      sim = numeric(0)
    ))
  }

  obs <- mean(w[[e1]] == w[[e2]])

  sim <- replicate(B, {
    a <- sample(w[[e1]])  # preserves counts
    b <- sample(w[[e2]])
    mean(a == b)
  })

  summary_tbl <- tibble::tibble(
    pair = paste(e1, e2, sep="-"),
    obs  = obs,
    p    = mean(sim >= obs),  # original empirical tail fraction
    p_mc = (sum(sim >= obs) + 1) / (B + 1), # finite-permutation p-value
    lo   = as.numeric(stats::quantile(sim, 0.025)),
    hi   = as.numeric(stats::quantile(sim, 0.975)),
    n_shared = nrow(w)
  )

  list(summary = summary_tbl, sim = sim)
}

res_FP <- pair_perm_test(by_caes, "Forest",  "Prairie")
res_FP$summary

res_FS <- pair_perm_test(by_caes, "Forest",  "Steppe")
res_FS$summary

res_PS <- pair_perm_test(by_caes, "Prairie", "Steppe")
res_PS$summary

triple_perm_test <- function(wide, e1, e2, e3, B = 9999, seed = 1) {
  stopifnot(all(c(e1, e2, e3) %in% names(wide)))
  set.seed(seed)
  w <- wide %>% dplyr::filter(!is.na(.data[[e1]]), !is.na(.data[[e2]]), !is.na(.data[[e3]]))

  if (nrow(w) == 0) {
    return(list(
      summary = tibble::tibble(triple = paste(e1, e2, e3, sep="-"),
                               obs = NA_real_, p = NA_real_, p_mc = NA_real_, lo = NA_real_, hi = NA_real_),
      sim = numeric(0),
      n_shared = 0
    ))
  }

  obs <- mean(w[[e1]] == w[[e2]] & w[[e2]] == w[[e3]])

  sim <- replicate(B, {
    a <- sample(w[[e1]])
    b <- sample(w[[e2]])
    c <- sample(w[[e3]])
    mean(a == b & b == c)
  })

  summary_tbl <- tibble::tibble(
    triple = paste(e1, e2, e3, sep="-"),
    obs  = obs,
    p    = mean(sim >= obs),  # original empirical tail fraction
    p_mc = (sum(sim >= obs) + 1) / (B + 1), # finite-permutation p-value
    lo   = as.numeric(stats::quantile(sim, 0.025)),
    hi   = as.numeric(stats::quantile(sim, 0.975)),
    n_shared = nrow(w)
  )

  list(summary = summary_tbl, sim = sim, n_shared = nrow(w))
}

res_triple <- triple_perm_test(by_caes, "Forest", "Prairie", "Steppe")
res_triple$summary


#Figure S3
sim_df <- bind_rows(
  tibble(comparison = res_FP$summary$pair, sim = res_FP$sim),
  tibble(comparison = res_FS$summary$pair, sim = res_FS$sim),
  tibble(comparison = res_PS$summary$pair, sim = res_PS$sim),
  tibble(comparison = res_triple$summary$triple, sim = res_triple$sim)
)

# summaries (rename pair/triple -> comparison)
sum_df <- bind_rows(
  res_FP$summary  %>% dplyr::rename(comparison = pair),
  res_FS$summary  %>% dplyr::rename(comparison = pair),
  res_PS$summary  %>% dplyr::rename(comparison = pair),
  res_triple$summary %>% dplyr::rename(comparison = triple)
)

levels_order <- c("Forest-Prairie","Forest-Steppe","Prairie-Steppe","Forest-Prairie-Steppe")

sim_df <- sim_df %>%
  mutate(comparison = factor(comparison, levels = levels_order))

sum_df <- sum_df %>%
  mutate(comparison = factor(comparison, levels = levels_order))

figure_s3 <- ggplot(sim_df, aes(x = sim)) +
  geom_histogram(bins = 80) +
  facet_grid(rows = vars(comparison),
             scales = "free_y",
             switch = "x") +
  geom_vline(data = sum_df, aes(xintercept = obs), linewidth = 1.1, color = "red") +
  geom_vline(data = sum_df, aes(xintercept = lo), linetype = "dashed") +
  geom_vline(data = sum_df, aes(xintercept = hi), linetype = "dashed") +
  labs(x = "Carbon Acquisition Ecological Strategies Agreement
      (proportion of shared genera)",
    y = "Permutation count"
  ) +
  theme_classic() +
  theme(
    strip.placement = "outside",
    axis.text.x = element_text(),
    axis.ticks.x = element_line()
  )

print(figure_s3)
print(sum_df, n = Inf)

pair_kappa <- function(wide, e1, e2) {
  x <- wide %>% select(all_of(c(e1, e2))) %>% drop_na()
  if (nrow(x) < 5) return(NA)
  irr::kappa2(x, weight = "unweighted")
}

k_FP <- pair_kappa(by_caes, "Forest",  "Prairie")
k_FS <- pair_kappa(by_caes, "Forest",  "Steppe")
k_PS <- pair_kappa(by_caes, "Prairie", "Steppe")

# Print concise summary
purrr::map(list(Forest_Prairie = k_FP, Forest_Steppe = k_FS, Prairie_Steppe = k_PS),
           ~ if (is.list(.x)) tibble(kappa = .x$value, se = .x$se, z = .x$z, p = .x$p.value) else NA)


triple_kappa <- function(wide, e1, e2, e3) {
  x <- wide %>%
    dplyr::select(all_of(c(e1, e2, e3))) %>%
    tidyr::drop_na()

  if (nrow(x) < 5) return(NA)

  irr::kappam.fleiss(x)
}

k_triple <- triple_kappa(by_caes, "Forest", "Prairie", "Steppe")
k_triple


stability <- df1 %>%
  distinct(genus, ecosystem, CAES) %>%        # <-- safeguard
  group_by(genus) %>%
  dplyr::summarise(
    n_ecos = n_distinct(ecosystem),
    n_caes = n_distinct(CAES),
    stable = case_when(
      n_ecos >= 2 & n_caes == 1 ~ "stable",
      n_ecos >= 2 & n_caes >= 2 ~ "switcher",
      TRUE ~ "single-ecosystem"
    ),
    .groups = "drop"
  )

# overall counts (and percents)
stability %>%
  dplyr::count(stable, name = "n") %>%
  mutate(pct = round(100 * n / sum(n), 1))


df_stability_all <- inner_join(df, stability, by = "genus")%>%
  filter(stable != "switcher")


# Table S4
table_sx <- inner_join(df_stability_all, taxonomy, by = "genus") %>%
  select(genus, domain, CAES, stable) %>%
  distinct() %>%  # this is the key step to get unique genera
  arrange(CAES, stable, domain, genus) %>%
  dplyr::rename(
    Genus = genus,
    Kingdom = domain,
    "CAES functional group" = CAES,
    Status = stable
  )

nrow(table_sx) # should be 220

# export
write.csv(table_sx, "Table_S4_CAES_taxa.csv", row.names = FALSE)


# --------------------------------------------------
# 1. Prepare data
# --------------------------------------------------

caes_data <- df1 %>%
  dplyr::select(genus, ecosystem, CAES) %>%
  dplyr::filter(
    !is.na(genus),
    !is.na(ecosystem),
    !is.na(CAES)
  ) %>%
  distinct()

# Check that each genus has only one CAES per ecosystem
duplicates <- caes_data %>%
  dplyr::count(genus, ecosystem) %>%
  dplyr::filter(n > 1)

if (nrow(duplicates) > 0) {
  print(duplicates)
  stop("Some genera have multiple CAES assignments within an ecosystem.")
}

# Ecosystems included in the study
ecosystems <- c("Forest", "Prairie", "Steppe")

stopifnot(all(ecosystems %in% unique(caes_data$ecosystem)))

strategies <- sort(unique(caes_data$CAES))

# --------------------------------------------------
# 2. Define comparisons
# --------------------------------------------------

comparisons <- list(
  "Forest-Prairie" = c("Forest", "Prairie"),
  "Forest-Steppe" = c("Forest", "Steppe"),
  "Prairie-Steppe" = c("Prairie", "Steppe"),
  "All three" = c("Forest", "Prairie", "Steppe")
)

# --------------------------------------------------
# 3. Function to calculate consistency
# --------------------------------------------------

calculate_consistency <- function(data, ecos, comparison) {

  # Only genera classified in every selected ecosystem
  shared <- data %>%
    dplyr::filter(ecosystem %in% ecos) %>%
    dplyr::group_by(genus) %>%
    dplyr::filter(n_distinct(ecosystem) == length(ecos)) %>%
    ungroup()

  # Overall agreement: one count per unique genus
  genus_status <- shared %>%
    dplyr::group_by(genus) %>%
    dplyr::summarise(
      n_caes = n_distinct(CAES),
      consistent = n_caes == 1,
      .groups = "drop"
    )

  overall <- genus_status %>%
    dplyr::summarise(
      comparison = comparison,
      shared = n(),
      consistent = sum(consistent),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      inconsistent = shared - consistent,
      consistency_pct = round(
        100 * consistent / shared, 1
      )
    ) %>%
    dplyr::select(
      comparison, shared, consistent,
      inconsistent, consistency_pct
    )

  # Within-CAES: unique genera for each strategy
  # Denominator = genera assigned in every compared ecosystem
  # and assigned to the focal strategy in at least one
  # Numerator = genus assigned to that strategy
  # in every compared ecosystem

  within_caes <- map_dfr(strategies, function(s) {

    strategy_genera <- shared %>%
      dplyr::filter(CAES == s) %>%
      dplyr::group_by(genus) %>%
      dplyr::summarise(
        n_ecos_with_strategy = n_distinct(ecosystem),
        .groups = "drop"
      )

    total <- nrow(strategy_genera)

    same <- sum(
      strategy_genera$n_ecos_with_strategy == length(ecos)
    )

    tibble(
      comparison = comparison,
      CAES = s,
      shared = total,
      consistent = same,
      inconsistent = total - same,
      consistency_pct = ifelse(
        total > 0,
        round(100 * same / total, 1),
        NA_real_
      )
    )
  })

  list(
    overall = overall,
    within_caes = within_caes
  )
}

# --------------------------------------------------
# 4. Run every ecosystem comparison
# --------------------------------------------------

results <- imap(
  comparisons,
  ~ calculate_consistency(
    caes_data,
    ecos = .x,
    comparison = .y
  )
)

# Overall consistency of CAES assignments among unique shared
# genera across pairs of ecosystems and all three ecosystems.

overall_results <- bind_rows(
  map(results, "overall")
)

print(overall_results, n = Inf)


# Table S3. Strategy-specific consistency of CAES assignments
# among shared genera across ecosystems.

within_caes_results <- bind_rows(
  map(results, "within_caes")
)

print(within_caes_results, n = Inf)

# Strategy-specific shared genera counts may exceed the total
# number of unique shared genera because genera that switch
# strategies are counted in more than one CAES group.

###################################################################################################
# Figure S4a
# Original figure input retained: df includes genera that switch strategies.
# Table S4 instead excludes switchers through df_stability_all.
make_venn_for_caes <- function(caes_label, dat){
  sub <- dplyr::filter(dat, CAES == caes_label)

  sets <- list(
    Forest  = unique(sub$genus[sub$ecosystem == "Forest"]),
    Prairie = unique(sub$genus[sub$ecosystem == "Prairie"]),
    Steppe  = unique(sub$genus[sub$ecosystem == "Steppe"])
  )

  fit <- eulerr::euler(sets)

  graphics::plot(
    fit,
    ellipses   = TRUE,
    quantities = TRUE,
    fills      = list(
      fill  = c("#6DBC86","#6DBC86","#6DBC86"),  # Forest, Prairie, Steppe
      alpha = 0.35
    ),
    edges      = list(col = "#333333"),
    labels     = list(col = "black", font = 2),
    main       = caes_label
  )
}

make_venn_for_caes("Passive (DOC)", df)

#Figure S4b
make_venn_for_caes <- function(caes_label, dat){
  sub <- dplyr::filter(dat, CAES == caes_label)

  sets <- list(
    Forest  = unique(sub$genus[sub$ecosystem == "Forest"]),
    Prairie = unique(sub$genus[sub$ecosystem == "Prairie"]),
    Steppe  = unique(sub$genus[sub$ecosystem == "Steppe"])
  )

  fit <- eulerr::euler(sets)

  graphics::plot(
    fit,
    ellipses   = TRUE,
    quantities = TRUE,
    fills      = list(
      fill  = c("#B1AF64","#B1AF64","#B1AF64"),  # Forest, Prairie, Steppe
      alpha = 0.35
    ),
    #edges=list(lty = 1),
    edges      = list(col = "#333333"),
    labels     = list(col = "black", font = 2),
    main       = caes_label
  )
}

make_venn_for_caes("Primary (Litter)", df)

#Figure S4c
make_venn_for_caes <- function(caes_label, dat){
  sub <- dplyr::filter(dat, CAES == caes_label)

  sets <- list(
    Forest  = unique(sub$genus[sub$ecosystem == "Forest"]),
    Prairie = unique(sub$genus[sub$ecosystem == "Prairie"]),
    Steppe  = unique(sub$genus[sub$ecosystem == "Steppe"])
  )

  fit <- eulerr::euler(sets)

  graphics::plot(
    fit,
    ellipses   = TRUE,
    quantities = TRUE,
    fills      = list(
      fill  = c("#DB9D85","#DB9D85","#DB9D85"),  # Forest, Prairie, Steppe
      alpha = 0.35
    ),
    edges      = list(col = "#333333"),
    labels     = list(col = "black", font = 2),
    main       = caes_label
  )
}

make_venn_for_caes("Secondary (Necromass)", df)


