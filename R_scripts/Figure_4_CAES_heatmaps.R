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
# Analysis: Substrate C assimilation profiles of CAES groups
# across forest, prairie, and steppe soils.
#
# Outputs:
#   - Passive consumer heatmap (Figure 4a)
#   - Primary decomposer heatmap (Figure 4b)
#   - Secondary decomposer heatmap (Figure 4c)
#
# Input files:
#   unfrac_taxonomy.csv
#   genus_13c_eaf.csv
#
# Run from the repository root; input CSV files are in Data/.
# Package dependencies: see README.md.
#
# Taxon lists correspond to those presented in Figure 4.
# ============================================================

library(dplyr)
library(tidyr)
library(stringr)
library(tibble)
library(pheatmap)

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

tax <- read.csv("unfrac_taxonomy.csv", header = TRUE)


tax_all <- tax %>% separate(taxon, c("domain", "phylum", "class", "order", "family", "genus"), 
                            sep = ".[a-z]__",  extra = "drop", fill = "right", remove = FALSE)

tax_all[,2:7] <- gsub("d__", "", gsub(".__", "", unlist(tax_all[,2:7])))

# Delete all cells containing 'uncultured' or 'unknown'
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

# Passive consumers (DOC)
D_taxa_keep <- c("d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Micromonosporales.f__Micromonosporaceae.g__Actinoplanes",
                 "d__Bacteria.p__Firmicutes.c__Bacilli.o__Bacillales.f__Bacillaceae.g__Bacillus",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Tistrellales.f__Geminicoccaceae.g__Candidatus_Alysiosphaera",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Cladosporiales.f__Cladosporiaceae.g__Cladosporium",
                 "d__Bacteria.p__Actinobacteriota.c__Thermoleophilia.o__Solirubrobacterales.f__Solirubrobacteraceae.g__Conexibacter",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Propionibacteriales.f__Nocardioidaceae.g__Marmoricola",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Frankiales.f__Geodermatophilaceae.g__Modestobacter",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Corynebacteriales.f__Mycobacteriaceae.g__Mycobacterium",
                 "d__Fungi.p__Basidiomycota.c__Tremellomycetes.o__Filobasidiales.f__Filobasidiaceae.g__Naganishia",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Pseudonocardiales.f__Pseudonocardiaceae.g__Pseudonocardia",
                 "d__Fungi.p__Mucoromycota.c__Mucoromycetes.o__Mucorales.f__Rhizopodaceae.g__Rhizopus",
                 "d__Bacteria.p__Verrucomicrobiota.c__Verrucomicrobiae.o__Verrucomicrobiales.f__Verrucomicrobiaceae.g__Roseimicrobium",
                 "d__Fungi.p__Rozellomycota.c__Rozellomycota_cls_Incertae_sedis.o__Rozellomycota_ord_Incertae_sedis.f__Rozellomycota_fam_Incertae_sedis.g__Rozellomycota_gen_Incertae_sedis",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Acetobacterales.f__Acetobacteraceae.__",
                 "d__Bacteria.p__Firmicutes.c__Bacilli.o__Bacillales.__.__",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Beijerinckiaceae.g__uncultured",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.__.__.__",
                 "d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Gemmatales.f__Gemmataceae.g__uncultured",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Frankiales.f__Geodermatophilaceae.__",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Micrococcales.f__Micrococcaceae.__",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Cytophagales.f__Microscillaceae.g__uncultured",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__uncultured.g__uncultured",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Venturiales.f__Sympoventuriaceae.__",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Micrococcales.f__Microbacteriaceae.g__Agromyces",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Chaetothyriales.f__Herpotrichiellaceae.g__Cladophialophora",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Cucurbitariaceae.g__Cucurbitariaceae_gen_Incertae_sedis",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Burkholderiales.f__Burkholderiaceae.g__Cupriavidus",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Nectriaceae.g__Fusarium",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Labraceae.g__Labrys",
                 "d__Fungi.p__Mortierellomycota.c__Mortierellomycetes.o__Mortierellales.f__Mortierellaceae.g__Linnemannia",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Rhizobiaceae.g__Mesorhizobium",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Beijerinckiaceae.g__Microvirga",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Periconiaceae.g__Periconia",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Phaeosphaeriaceae.g__Phaeosphaeriaceae_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Cucurbitariaceae.g__Pyrenochaet",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Pyrenochaetopsidaceae.g__Pyrenochaetopsis",
                 "d__Fungi.p__Basidiomycota.c__Tremellomycetes.o__Filobasidiales.f__Piskurozymaceae.g__Solicoccozyma",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Burkholderiales.f__Comamonadaceae.__",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Didymellaceae.__",
                 "d__Fungi.p__Ascomycota.c__Leotiomycetes.o__Helotiales.f__Helotiales_fam_Incertae_sedis.__",
                 "d__Fungi.p__Basidiomycota.c__Tremellomycetes.o__Trichosporonales.f__Trichosporonaceae.g__Apiotrichum",
                 "d__Fungi.p__Chytridiomycota.c__Rhizophydiomycetes.o__Rhizophydiales.f__Alphamycetaceae.g__Betamyces",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Xanthobacteraceae.g__Bradyrhizobium",
                 "d__Fungi.p__Basidiomycota.c__Agaricomycetes.o__Cantharellales.f__Ceratobasidiaceae.g__Ceratobasidium",
                 "d__Fungi.p__Ascomycota.c__Leotiomycetes.o__Helotiales.f__Helotiales_fam_Incertae_sedis.g__Helotiales_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Leotiomycetes.o__Helotiales.f__Helotiales_fam_Incertae_sedis.g__Leohumicola",
                 "d__Fungi.p__Mucoromycota.c__Mucoromycetes.o__Mucorales.f__Mucoraceae.g__Mucor",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Myrmecridiales.f__Myrmecridiaceae.g__Myrmecridium",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Nectriaceae.g__Neonectria",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Glomerellales.f__Plectosphaerellaceae.g__Plectosphaerella",
                 "d__Fungi.p__Kickxellomycota.c__Ramicandelaberomycetes.o__Ramicandelaberales.f__Ramicandelaberaceae.g__Ramicandelaber",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Hypocreales_fam_Incertae_sedis.g__Sesquicillium",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Ophiostomatales.f__Ophiostomataceae.g__Sporothrix",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Stachybotryaceae.g__Striatibotrys",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Nectriaceae.g__Thelonectria",
                 "d__Bacteria.p__Acidobacteriota.c__Acidobacteriae.__.__.__",
                 "d__Bacteria.p__Chloroflexi.c__Ktedonobacteria.o__Ktedonobacterales.f__Ktedonobacteraceae.__",
                 "d__Fungi.p__Mortierellomycota.c__Mortierellomycetes.o__Mortierellales.f__Mortierellaceae.__",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Elsterales.f__URHD0088.g__URHD0088")

# Primary decomposers (litter)
L_taxa_keep <- c("d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Gammaproteobacteria_Incertae_Sedis.f__Unknown_Family.g__Acidibacter",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Chitinophagales.f__Chitinophagaceae.g__Aurantisolimonas",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Rhizobiales_Incertae_Sedis.g__Bauldia",
                 "d__Bacteria.p__Myxococcota.c__Polyangia.o__Polyangiales.f__BIrii41.g__BIrii41",
                 "d__Bacteria.p__Entotheonellaeota.c__Entotheonellia.o__Entotheonellales.f__Entotheonellaceae.g__Candidatus_Entotheonella",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__CCD24.f__CCD24.g__CCD24",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Pseudonocardiales.f__Pseudonocardiaceae.g__Crossiella",
                 "d__Fungi.p__Ascomycota.c__Pezizomycotina_cls_Incertae_sedis.o__Pezizomycotina_ord_Incertae_sedis.f__Pezizomycotina_fam_Incertae_sedis.g__Hormiactis",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Hyphomicrobiaceae.g__Hyphomicrobium",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Burkholderiales.f__Nitrosomonadaceae.g__MND1",
                 "d__Bacteria.p__Nitrospirota.c__Nitrospiria.o__Nitrospirales.f__Nitrospiraceae.g__Nitrospira",
                 "d__Fungi.p__Chytridiomycota.c__Spizellomycetes.o__Spizellomycetales.f__Powellomycetaceae.g__Powellomyces",
                 "d__Bacteria.p__Chloroflexi.c__TK10.o__TK10.f__TK10.g__TK10",
                 "d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.__.__.__",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__uncultured.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Armatimonadota.c__uncultured.o__uncultured.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Azospirillales.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Chitinophagales.f__Chitinophagaceae.g__uncultured",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Elsterales.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Gemmatales.f__Gemmataceae.__",
                 "d__Bacteria.p__Myxococcota.c__Polyangia.o__Polyangiales.f__Sandaracinaceae.g__uncultured",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Sordariales.__.__",
                 "d__Bacteria.p__Acidobacteriota.c__Vicinamibacteria.o__Vicinamibacterales.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Xanthobacteraceae.g__uncultured",
                 "d__Bacteria.p__Acidobacteriota.c__Vicinamibacteria.o__Vicinamibacterales.f__Vicinamibacteraceae.g__Vicinamibacteraceae",
                 "d__Bacteria.p__Acidobacteriota.c__Acidobacteriae.o__Bryobacterales.f__Bryobacteraceae.g__Bryobacter",
                 "d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Gemmatales.f__Gemmataceae.g__Gemmata",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Sordariales.f__Chaetomiaceae.g__Humicola",
                 "d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__IMCC26256.f__IMCC26256.g__IMCC26256",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Rhizobiales_Incertae_Sedis.g__Nordella",
                 "d__Bacteria.p__Planctomycetota.c__OM190.o__OM190.f__OM190.g__OM190",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Hyphomicrobiaceae.g__Pedomicrobium",
                 "d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Pirellulales.f__Pirellulaceae.g__Pir4_lineage",
                 "d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Pirellulales.f__Pirellulaceae.g__Pirellula",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Sporormiaceae.g__Preussia",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Reyranellales.f__Reyranellaceae.g__Reyranella",
                 "d__Bacteria.p__Methylomirabilota.c__Methylomirabilia.o__Rokubacteriales.f__Rokubacteriales.g__Rokubacteriales",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Sordariales.f__Chaetomiaceae.g__Staphylotrichum",
                 "d__Fungi.p__Ascomycota.c__Leotiomycetes.o__Helotiales.f__Helotiales_fam_Incertae_sedis.g__Tetracladium",
                 "d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__uncultured.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.__.__.__",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Burkholderiales.__.__",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Sordariales.f__Chaetomiaceae.__",
                 "d__Bacteria.p__Desulfobacterota.c__uncultured.o__uncultured.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Actinobacteriota.c__Thermoleophilia.o__Gaiellales.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Actinobacteriota.c__Thermoleophilia.o__Gaiellales.__.__",
                 "d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.__.__",
                 "d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Verrucomicrobiota.c__Verrucomicrobiae.o__Pedosphaerales.f__Pedosphaeraceae.g__uncultured",
                 "d__Bacteria.p__Actinobacteriota.c__Thermoleophilia.o__uncultured.f__uncultured.g__uncultured",
                 "d__Bacteria.p__Acidobacteriota.c__Vicinamibacteria.o__Vicinamibacterales.__.__",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Xanthobacteraceae.__",
                 "d__Bacteria.p__Planctomycetota.c__Phycisphaerae.o__Tepidisphaerales.f__WD2101_soil_group.g__WD2101_soil_group",
                 "d__Bacteria.p__Methylomirabilota.c__Methylomirabilia.o__Rokubacteriales.f__WX65.g__WX65",
                 "d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Gemmatales.f__Gemmataceae.g__Zavarzinella",
                 "d__Bacteria.p__Verrucomicrobiota.c__Verrucomicrobiae.o__Chthoniobacterales.f__Chthoniobacteraceae.g__Chthoniobacter",
                 "d__Bacteria.p__Chloroflexi.c__Ktedonobacteria.o__Ktedonobacterales.f__Ktedonobacteraceae.g__Ktedonobacter",
                 "d__Bacteria.p__Verrucomicrobiota.c__Verrucomicrobiae.o__Opitutales.f__Opitutaceae.g__Opitutus",
                 "d__Fungi.p__Ascomycota.c__Orbiliomycetes.o__Orbiliales.f__Orbiliaceae.g__Orbiliaceae_gen_Incertae_sedis",
                 "d__Bacteria.p__Planctomycetota.c__Pla4_lineage.o__Pla4_lineage.f__Pla4_lineage.g__Pla4_lineage",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Ophiocordycipitaceae.g__Tolypocladium",
                 "d__Bacteria.p__Gemmatimonadota.c__Gemmatimonadetes.o__Gemmatimonadales.f__Gemmatimonadaceae.g__uncultured",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Chaetothyriales.f__Herpotrichiellaceae.__",
                 "d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.f__Ilumatobacteraceae.g__uncultured",
                 "d__Bacteria.p__Chloroflexi.c__Ktedonobacteria.o__Ktedonobacterales.f__Ktedonobacteraceae.g__uncultured",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Micropepsales.f__Micropepsaceae.__",
                 "d__Bacteria.p__Myxococcota.c__Polyangia.o__Polyangiales.f__Polyangiaceae.__",
                 "d__Bacteria.p__Actinobacteriota.c__Thermoleophilia.o__Solirubrobacterales.f__Solirubrobacteraceae.__")

# Secondary decomposers (necromass)
N_taxa_keep <- c("d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Eurotiales.f__Aspergillaceae.g__Aspergillus",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Lentitheciaceae.g__Darksidea",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Mycosphaerellales.f__Teratosphaeriaceae.g__Elasticomyces",
                 "d__Fungi.p__Fungi_phy_Incertae_sedis.c__Fungi_cls_Incertae_sedis.o__Fungi_ord_Incertae_sedis.f__Fungi_fam_Incertae_sedis.g__Fungi_gen_Incertae_sedis",
                 "d__Fungi.p__Basidiomycota.c__Agaricomycetes.o__Geastrales.f__Geastraceae.g__Geastrum",
                 "d__Fungi.p__Chytridiomycota.c__Lobulomycetes.o__Lobulomycetales.f__Lobulomycetales_fam_Incertae_sedis.g__Lobulomycetales_gen_Incertae_sedis",
                 "d__Fungi.p__Basidiomycota.c__Malasseziomycetes.o__Malasseziales.f__Malasseziaceae.g__Malassezia",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Onygenales.f__Onygenaceae.g__Malbranchea",
                 "d__Fungi.p__Glomeromycota.c__Glomeromycetes.o__Glomerales.f__Glomeraceae.g__Microdominikia",
                 "d__Fungi.p__Mortierellomycota.c__Mortierellomycetes.o__Mortierellales.f__Mortierellaceae.g__Mortierella",
                 "d__Fungi.p__Mortierellomycota.c__Mortierellomycetes.o__Mortierellales.f__Mortierellaceae.g__Mortierellaceae_gen_Incertae_sedis",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Propionibacteriales.f__Nocardioidaceae.g__Nocardioides",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Pleosporales_fam_Incertae_sedis.g__Pleosporales_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Onygenales.f__Gymnoascaceae.g__Pseudoarachniotus",
                 "d__Fungi.p__Chytridiomycota.c__Rhizophlyctidomycetes.o__Rhizophlyctidales.f__Rhizophlyctidaceae.g__Rhizophlyctis",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Sphingomonadales.f__Sphingomonadaceae.g__Sphingomonas",
                 "d__Fungi.p__Chytridiomycota.c__Spizellomycetes.o__Spizellomycetales.f__Spizellomycetales_fam_Incertae_sedis.g__Spizellomycetales_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Sporormiaceae.g__Sporormiaceae_gen_Incertae_sedis",
                 "d__Bacteria.p__Acidobacteriota.c__Thermoanaerobaculia.o__Thermoanaerobaculales.f__Thermoanaerobaculaceae.g__Subgroup_10",
                 "d__Fungi.p__Zoopagomycota.c__Zoopagomycetes.o__Zoopagales.f__Piptocephalidaceae.g__Syncephalis",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Onygenales.f__Ajellomycetaceae.__",
                 "d__Bacteria.p__Acidobacteriota.c__Blastocatellia.o__Blastocatellales.f__Blastocatellaceae.__",
                 "d__Fungi.p__Glomeromycota.c__Glomeromycetes.o__Glomerales.f__Glomeraceae.__",
                 "d__Bacteria.p__Myxococcota.c__Myxococcia.o__Myxococcales.f__Myxococcaceae.__",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Sphingomonadales.f__Sphingomonadaceae.__",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Frankiales.f__Sporichthyaceae.g__uncultured",
                 "d__Bacteria.p__Myxococcota.c__Myxococcia.o__Myxococcales.f__Vulgatibacteraceae.g__Vulgatibacter",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Stachybotryaceae.g__Achroiostachys",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Cytophagales.f__Hymenobacteraceae.g__Adhaeribacter",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Sphingobacteriales.f__AKYH767.g__AKYH767",
                 "d__Fungi.p__Ascomycota.c__Archaeorhizomycetes.o__Archaeorhizomycetales.f__Archaeorhizomycetaceae.g__Archaeorhizomyces",
                 "d__Bacteria.p__Acidobacteriota.c__Acidobacteriae.o__Acidobacteriales.f__Koribacteraceae.g__Candidatus_Koribacter",
                 "d__Fungi.p__Chytridiomycota.c__Chytridiomycota_cls_Incertae_sedis.o__Chytridiomycota_ord_Incertae_sedis.f__Chytridiomycota_fam_Incertae_sedis.g__Chytridiomycota_gen_Incertae_sedis",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Sphingobacteriales.f__env.OPS_17.g__env.OPS_17",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Eurotiomycetes_ord_Incertae_sedis.f__Eurotiomycetes_fam_Incertae_sedis.g__Eurotiomycetes_gen_Incertae_sedis",
                 "d__Bacteria.p__Gemmatimonadota.c__Gemmatimonadetes.o__Gemmatimonadales.f__Gemmatimonadaceae.g__Gemmatimonas",
                 "d__Fungi.p__Ascomycota.c__Saccharomycetes.o__Saccharomycetales.f__Lipomycetaceae.g__Lipomyces",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Burkholderiales.f__Oxalobacteraceae.g__Massilia",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Onygenales.f__Onygenales_fam_Incertae_sedis.g__Onygenales_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Orbiliomycetes.o__Orbiliales.f__Orbiliales_fam_Incertae_sedis.g__Orbiliales_gen_Incertae_sedis",
                 "d__Bacteria.p__Firmicutes.c__Bacilli.o__Paenibacillales.f__Paenibacillaceae.g__Paenibacillus",
                 "d__Fungi.p__Ascomycota.c__Pezizomycotina_cls_Incertae_sedis.o__Pezizomycotina_ord_Incertae_sedis.f__Pezizomycotina_fam_Incertae_sedis.g__Pezizomycotina_gen_Incertae_sedis",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Caulobacterales.f__Caulobacteraceae.g__Phenylobacterium",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Pseudomonadales.f__Pseudomonadaceae.g__Pseudomonas",
                 "d__Bacteria.p__Acidobacteriota.c__Blastocatellia.o__Pyrinomonadales.f__Pyrinomonadaceae.g__RB41",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Sphingobacteriales.f__Sphingobacteriaceae.g__Solitalea",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Sordariomycetes_ord_Incertae_sedis.f__Sordariomycetes_fam_Incertae_sedis.g__Sordariomycetes_gen_Incertae_sedis",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Streptomycetales.f__Streptomycetaceae.g__Streptomyces",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Stachybotryaceae.g__Striaticonidium",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Caulobacterales.f__Hyphomonadaceae.g__SWB02",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Eurotiales.f__Trichocomaceae.g__Talaromyces",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Chitinophagales.f__Chitinophagaceae.g__Terrimonas",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Hypocreaceae.g__Trichoderma",
                 "d__Fungi.p__Ascomycota.__.__.__.__",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Bionectriaceae.__",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Chaetothyriales.__.__",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Chaetothyriales.__.__",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Chitinophagales.__.__",
                 "d__Fungi.p__Ascomycota.c__Leotiomycetes.o__Helotiales.__.__",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Nectriaceae.__",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Burkholderiales.f__Oxalobacteraceae.__",
                 "d__Fungi.p__Ascomycota.c__Leotiomycetes.o__Thelebolales.f__Pseudeurotiaceae.__",
                 "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Rhizobiaceae.__",
                 "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Xanthomonadales.f__Xanthomonadaceae.__",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Venturiales.f__Venturiales_fam_Incertae_sedis.g__Venturiales_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Bionectriaceae.g__Verruciconidia",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Onygenales.f__Onygenales_fam_Incertae_sedis.g__Arthropsis",
                 "d__Fungi.p__Basidiomycota.c__Agaricomycetes.o__Agaricales.f__Lycoperdaceae.g__Calvatia",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Microascales.f__Microascaceae.g__Cephalotrichum",
                 "d__Fungi.p__Ascomycota.c__Eurotiomycetes.o__Chaetothyriales.f__Chaetothyriales_fam_Incertae_sedis.g__Chaetothyriales_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Chaetosphaeriales.f__Chaetosphaeriaceae.g__Chloridium",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Coniochaetales.f__Cordanaceae.g__Cordana",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Chitinophagales.f__Chitinophagaceae.g__Edaphobaculum",
                 "d__Fungi.p__Rozellomycota.c__Rozellomycotina_cls_Incertae_sedis.o__GS11.f__GS11_fam_Incertae_sedis.g__GS11_gen_Incertae_sedis",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Streptomycetales.f__Streptomycetaceae.g__Kitasatospora",
                 "d__Fungi.p__Basidiomycota.c__Agaricomycetes.o__Agaricales.f__Lycoperdaceae.g__Lycoperdon",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Hypocreales.f__Niessliaceae.g__Niesslia",
                 "d__Fungi.p__Ascomycota.c__Leotiomycetes.o__Helotiales.f__Myxotrichaceae.g__Oidiodendron",
                 "d__Fungi.p__Ascomycota.c__Dothideomycetes.o__Pleosporales.f__Thyridariaceae.g__Parathyridaria",
                 "d__Bacteria.p__Bacteroidota.c__Bacteroidia.o__Sphingobacteriales.f__Sphingobacteriaceae.g__Pedobacter",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Glomerellales.f__Plectosphaerellaceae.g__Plectosphaerellaceae_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.o__Sordariales.f__Podosporaceae.g__Podospora",
                 "d__Fungi.p__Ascomycota.c__Saccharomycetes.o__Saccharomycetales.f__Saccharomycetales_fam_Incertae_sedis.g__Saccharomycetales_gen_Incertae_sedis",
                 "d__Fungi.p__Ascomycota.c__Leotiomycetes.o__Helotiales.f__Helotiaceae.g__Scytalidium",
                 "d__Fungi.p__Basidiomycota.c__Microbotryomycetes.o__Sporidiobolales.f__Sporidiobolales_fam_Incertae_sedis.g__Sporidiobolales_gen_Incertae_sedis",
                 "d__Bacteria.p__Acidobacteriota.c__Subgroup_11.o__Subgroup_11.f__Subgroup_11.g__Subgroup_11",
                 "d__Fungi.p__Basidiomycota.c__Agaricomycetes.o__Trechisporales.f__Hydnodontaceae.g__Trechispora",
                 "d__Fungi.p__Basidiomycota.c__Tremellomycetes.o__Tremellales.f__Tremellaceae.g__Tremella",
                 "d__Fungi.p__Basidiomycota.__.__.__.__",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Micromonosporales.f__Micromonosporaceae.__",
                 "d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Propionibacteriales.f__Nocardioidaceae.__",
                 "d__Bacteria.p__Chloroflexi.c__Chloroflexia.o__Chloroflexales.f__Roseiflexaceae.g__uncultured",
                 "d__Fungi.p__Ascomycota.c__Sordariomycetes.__.__.__")

# Read EAF data once; retain the original exclusions and summary method.
eaf <- read.csv("genus_13C_eaf.csv", header = TRUE) %>%
  mutate(taxon = str_trim(taxon)) %>%
  filter(!taxon %in% c("thermoanaerobacterium", "halobacterium")) %>%
  select(taxon, treatment, ecosystem, EAF)

eaf$interact <- interaction(eaf$treatment, eaf$ecosystem)

eaf_summary <- eaf %>%
  summarySE(measurevar = "EAF",
            groupvars = c("taxon", "treatment", "ecosystem", "interact")) %>%
  inner_join(taxonomy, by = "taxon")

# Column order used in the original Figure 4 panels.
forest_cols  <- c("13C.DOC.Forest", "13C.Litter.Forest", "13C.Necromass.Forest")
prairie_cols <- c("13C.DOC.Prairie", "13C.Litter.Prairie", "13C.Necromass.Prairie")
steppe_cols  <- c("13C.DOC.Steppe", "13C.Litter.Steppe", "13C.Necromass.Steppe")
heat_cols <- c(forest_cols, prairie_cols, steppe_cols)

# Retain taxa present in all substrate-ecosystem combinations and
# with a mean EAF of at least 0.05 in at least one combination.
make_heat_matrix <- function(taxa_keep) {
  dat <- eaf_summary %>%
    filter(taxon %in% taxa_keep)

  all_combos <- dat %>% distinct(ecosystem, treatment)
  if (nrow(all_combos) != length(heat_cols) ||
      !setequal(as.character(dat$interact), heat_cols)) {
    stop("Expected all nine substrate-ecosystem combinations.")
  }

  taxa_all_combos <- dat %>%
    distinct(taxon, ecosystem, treatment) %>%
    count(taxon, name = "n_combos") %>%
    filter(n_combos == nrow(all_combos)) %>%
    pull(taxon)

  heat_long <- dat %>%
    filter(taxon %in% taxa_all_combos) %>%
    group_by(taxon) %>%
    filter(max(EAF, na.rm = TRUE) >= 0.05) %>%
    ungroup() %>%
    distinct(taxon, genus, interact, EAF)

  # Do not silently average conflicting records or distinct taxa
  # that share the same genus label.
  duplicates <- heat_long %>%
    count(genus, interact) %>%
    filter(n > 1)
  if (nrow(duplicates) > 0) {
    print(duplicates)
    stop("Non-unique genus-by-treatment/ecosystem records.")
  }

  mat <- heat_long %>%
    select(genus, EAF, interact) %>%
    pivot_wider(names_from = interact, values_from = EAF,
                values_fill = list(EAF = 0)) %>%
    select(genus, all_of(heat_cols)) %>%
    column_to_rownames("genus")

  stopifnot(nrow(mat) > 0L, ncol(mat) == 9L,
            all(vapply(mat, is.numeric, logical(1))))
  mat
}

# Standardize across the three substrates separately for each genus
# within each ecosystem. Constant rows receive zero as in the original.
z_by_row <- function(mat) {
  out <- t(apply(mat, 1, function(x) {
    s <- sd(x, na.rm = TRUE)
    if (is.na(s) || s == 0) {
      rep(0, length(x))
    } else {
      as.numeric(scale(x))
    }
  }))
  dimnames(out) <- dimnames(mat)
  out
}

standardize_ecosystems <- function(dat) {
  cbind(
    z_by_row(as.matrix(dat[, forest_cols, drop = FALSE])),
    z_by_row(as.matrix(dat[, prairie_cols, drop = FALSE])),
    z_by_row(as.matrix(dat[, steppe_cols, drop = FALSE]))
  )
}

# Shared column annotations and original treatment colors.
ann_df <- data.frame(
  Treatment = rep(c("DOC", "Litter", "Necromass"), 3),
  row.names = heat_cols
)

ann_colors <- list(
  Treatment = c(
    "DOC" = "#6DBC86",
    "Litter" = "#B1AF64",
    "Necromass" = "#DB9D85"
  )
)

plot_caes_heatmap <- function(mat) {
  pheatmap(mat, cluster_rows = TRUE, cluster_cols = FALSE,
           border_color = "black", annotation_col = ann_df,
           annotation_colors = ann_colors)
}

# Figure 4a: Passive consumers
df_heat_D <- make_heat_matrix(D_taxa_keep)
df_heat_D_z_ecosys <- standardize_ecosystems(df_heat_D)
p_D <- plot_caes_heatmap(df_heat_D_z_ecosys)

# Figure 4b: Primary decomposers
df_heat_L <- make_heat_matrix(L_taxa_keep)
df_heat_L_z_ecosys <- standardize_ecosystems(df_heat_L)
p_L <- plot_caes_heatmap(df_heat_L_z_ecosys)

# Figure 4c: Secondary decomposers
df_heat_N <- make_heat_matrix(N_taxa_keep)
df_heat_N_z_ecosys <- standardize_ecosystems(df_heat_N)
p_N <- plot_caes_heatmap(df_heat_N_z_ecosys)
