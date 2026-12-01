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
# Analysis: Substrate C mineralization and partitioning among
# soil organic matter (SOM) fractions across ecosystems.
#
# Outputs:
#   - Proportional cumulative C mineralization (Figure 2a)
#   - Absolute cumulative C mineralization (Figure 2b)
#   - Distribution of substrate-derived C among SOM fractions
#     (Figure 2c-e)
#
# Input files:
#   cumulative_c_mineralization_proportion.csv
#   cumulative_c_mineralization_absolute.csv
#   som_fraction_c_proportion.csv
#
# Run from the repository root; input CSV files are in Data/.
# Package dependencies: see README.md.
# ============================================================


# ============================================================
# 1. Load required R packages
# ============================================================

library(plyr)
library(tidyverse)
library(reshape2)
library(ggplot2)


# ============================================================
# 2. Function to calculate descriptive statistics
# ============================================================

# Calculate sample size, mean, standard deviation,
# standard error, and confidence interval for each group.

summarySE <- function(data = NULL, measurevar, groupvars = NULL,
                      na.rm = FALSE, conf.interval = 0.95,
                      .drop = TRUE) {

  # Calculate sample size, optionally excluding missing values
  length2 <- function(x, na.rm = FALSE) {
    if (na.rm) sum(!is.na(x))
    else length(x)
  }

  # Calculate sample size, mean, and standard deviation
  datac <- ddply(
    data, groupvars, .drop = .drop,
    .fun = function(xx, col) {
      c(N = length2(xx[[col]], na.rm = na.rm),
        mean = mean(xx[[col]], na.rm = na.rm),
        sd = sd(xx[[col]], na.rm = na.rm))
    },
    measurevar
  )

  # Rename the mean column
  datac <- plyr::rename(datac, c("mean" = measurevar))

  # Calculate standard error
  datac$se <- datac$sd / sqrt(datac$N)

  # Calculate confidence interval using the t-distribution
  ciMult <- qt(conf.interval / 2 + 0.5, datac$N - 1)
  datac$ci <- datac$se * ciMult

  return(datac)
}


# ============================================================
# 3. Define input data directory
# ============================================================

# Run this script from the repository's main directory.
# Input files are stored in the following directory.

DATA_DIR <- "Data"

# ============================================================
# 4. Figure 2a: Cumulative substrate C mineralization
#    expressed as a proportion of added substrate C
# ============================================================

# Import cumulative proportional mineralization data
cum_min_prop <- read.csv(
  file.path(DATA_DIR, "cumulative_c_mineralization_proportion.csv")
)

# Create substrate-by-ecosystem grouping variable
cum_min_prop$interact <- interaction(
  cum_min_prop$C.Source.type,
  cum_min_prop$Ecosystem
)

# Convert data from wide to long format
cum_min_prop_long <- reshape2::melt(
  cum_min_prop,
  id.vars = c("Ecosystem", "C.Source.type", "interact")
)

# Calculate mean and standard error for each sampling day,
# ecosystem, and substrate type
cum_min_prop_long_se <- summarySE(
  cum_min_prop_long,
  measurevar = "value",
  groupvars = c("variable", "Ecosystem",
                "C.Source.type", "interact")
)

# Specify ecosystem and substrate ordering
cum_min_prop_long_se$Ecosystem <- factor(
  cum_min_prop_long_se$Ecosystem,
  levels = c("Forest", "Prairie", "Steppe")
)

cum_min_prop_long_se$C.Source.type <- factor(
  cum_min_prop_long_se$C.Source.type,
  levels = c("DOC", "Litter", "Necromass")
)

# Extract incubation day from column names
cum_min_prop_long_se$day <- as.numeric(
  gsub("X", "", cum_min_prop_long_se$variable)
)

# Generate Figure 1a
fig2a <- ggplot(
  cum_min_prop_long_se,
  aes(x = day, y = value, group = interact)
) +

  geom_errorbar(
    aes(ymin = value - se, ymax = value + se),
    colour = "black", width = 0.2
  ) +

  geom_line(aes(colour = C.Source.type), size = 2.2) +

  geom_point(
    aes(shape = Ecosystem, fill = Ecosystem),
    size = 5, colour = "black"
  ) +

  scale_shape_manual(values = c(21, 24, 22)) +

  scale_fill_manual(
    values = c("#808080", "#CCCCCC", "white")
  ) +

  scale_y_continuous(
    limits = c(0, 0.60),
    breaks = c(0.00, 0.15, 0.30, 0.45, 0.60)
  ) +

  xlab("Time (days)") +

  ylab("Cumulative C mineralization\n(proportion of substrate C)") +

  scale_colour_manual(
    values = c("#6DBC86", "#B1AF64", "#DB9D85")
  ) +

  theme_classic() +

  theme(
    axis.line = element_line(size = 1),
    axis.ticks = element_line(size = 1.5),
    axis.ticks.length = unit(0.2, "cm"),
    axis.text = element_text(color = "black", size = 16),
    axis.title = element_text(size = 22),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 18)
  )

print(fig2a)


# ============================================================
# 5. Figure 2b: Cumulative substrate C mineralization
#    expressed as mg C per g soil
# ============================================================

# Import cumulative substrate mineralization data
cum_min <- read.csv(
  file.path(DATA_DIR, "cumulative_c_mineralization_absolute.csv")
)

# Create substrate-by-ecosystem grouping variable
cum_min$interact <- interaction(
  cum_min$C.Source.type,
  cum_min$Ecosystem
)

# Convert data from wide to long format
cum_min_long <- reshape2::melt(
  cum_min,
  id.vars = c("Ecosystem", "C.Source.type", "interact")
)

# Calculate mean and standard error for each sampling day,
# ecosystem, and substrate type
cum_min_long_se <- summarySE(
  cum_min_long,
  measurevar = "value",
  groupvars = c("variable", "Ecosystem",
                "C.Source.type", "interact")
)

# Specify ecosystem and substrate ordering
cum_min_long_se$Ecosystem <- factor(
  cum_min_long_se$Ecosystem,
  levels = c("Forest", "Prairie", "Steppe")
)

cum_min_long_se$C.Source.type <- factor(
  cum_min_long_se$C.Source.type,
  levels = c("DOC", "Litter", "Necromass")
)

# Extract incubation day from column names
cum_min_long_se$day <- as.numeric(
  gsub("X", "", cum_min_long_se$variable)
)

# Generate Figure 1b
fig2b <- ggplot(
  cum_min_long_se,
  aes(x = day, y = value, group = interact)
) +

  geom_errorbar(
    aes(ymin = value - se, ymax = value + se),
    colour = "black", width = 0.2
  ) +

  geom_line(aes(colour = C.Source.type), size = 2.2) +

  geom_point(
    aes(shape = Ecosystem, fill = Ecosystem),
    size = 5, colour = "black", stroke = 0.5
  ) +

  scale_shape_manual(values = c(21, 24, 22)) +

  scale_fill_manual(
    values = c("#808080", "#CCCCCC", "white")
  ) +

  xlab("Time (days)") +

  ylab("Cumulative C mineralization\n(mg C g-1)") +

  scale_colour_manual(
    values = c("#6DBC86", "#B1AF64", "#DB9D85")
  ) +

  theme_classic() +

  theme(
    axis.line = element_line(size = 1),
    axis.ticks = element_line(size = 1.5),
    axis.ticks.length = unit(0.2, "cm"),
    axis.text = element_text(color = "black", size = 16),
    axis.title = element_text(size = 22),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 18)
  )

print(fig2b)


# ============================================================
# 6. Figures 2c-e: Distribution of substrate-derived carbon
#    among soil organic matter fractions
#
# Figure 2c: DOC
# Figure 2d: Litter
# Figure 2e: Necromass
#
# LF   = Free particulate organic matter (free POM)
# POM  = Occluded particulate organic matter (occluded POM)
# MAOM = Mineral-associated organic matter
# ============================================================

# Import substrate-derived carbon fractionation data
# and retain variables required for plotting.
# Sample N70 was excluded from the original analysis.

socf <- read_csv(
  file.path(DATA_DIR, "som_fraction_c_proportion.csv")
) %>%
  dplyr::select(
    sample, plot, ecosystem, treatment, LF, POM, MAOM
  ) %>%
  dplyr::filter(sample != "N70")

# Convert soil fraction data from wide to long format
socf_long <- socf %>%
  pivot_longer(
    cols = c(LF, POM, MAOM),
    names_to = "SOC_fraction",
    values_to = "value"
  )

# Calculate mean and standard error for each ecosystem,
# substrate type, and soil organic matter fraction
socf_summary <- socf_long %>%
  group_by(ecosystem, treatment, SOC_fraction) %>%
  dplyr::summarize(
    mean = mean(value, na.rm = TRUE),
    se = sd(value, na.rm = TRUE) /
      sqrt(sum(!is.na(value))),
    .groups = "drop"
  )

# Specify substrate, ecosystem, and soil fraction ordering
socf_summary$treatment <- factor(
  socf_summary$treatment,
  levels = c("DOC", "Litter", "Necromass")
)

socf_summary$ecosystem <- factor(
  socf_summary$ecosystem,
  levels = c("Forest", "Prairie", "Steppe")
)

socf_summary$SOC_fraction <- factor(
  socf_summary$SOC_fraction,
  levels = c("LF", "POM", "MAOM")
)

# Create substrate-by-ecosystem grouping variable
socf_summary$interact <- interaction(
  socf_summary$treatment,
  socf_summary$ecosystem,
  sep = "."
)

# Generate Figures 1c-e
# Colors represent substrate types, whereas color intensity
# distinguishes ecosystems within each substrate type.

fig2cde <- ggplot(
  socf_summary,
  aes(x = SOC_fraction, y = mean, fill = interact)
) +

  geom_col(
    position = position_dodge(),
    width = 0.8,
    color = "black"
  ) +

  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    position = position_dodge(width = 0.8),
    width = 0.25
  ) +

  facet_wrap(~ treatment, scales = "free_y") +

  scale_x_discrete(
    labels = c(
      "LF" = "Free\nPOM",
      "POM" = "Occluded\nPOM",
      "MAOM" = "MAOM"
    )
  ) +

  xlab(NULL) +

  ylab("Proportion of substrate C") +

  scale_fill_manual(
    name = "Ecosystem",

    values = c(
      "DOC.Forest" = "#6DBC86",
      "DOC.Prairie" = "#85eda6",
      "DOC.Steppe" = "#dcfae5",
      "Litter.Forest" = "#B1AF64",
      "Litter.Prairie" = "#e8e692",
      "Litter.Steppe" = "#f7f6d0",
      "Necromass.Forest" = "#DB9D85",
      "Necromass.Prairie" = "#ffb79c",
      "Necromass.Steppe" = "#fcdfd4"
    ),

    # Display a single grayscale ecosystem legend
    breaks = c("DOC.Forest", "DOC.Prairie", "DOC.Steppe"),

    labels = c("Forest", "Prairie", "Steppe"),

    guide = guide_legend(
      override.aes = list(
        fill = c("#808080", "#CCCCCC", "white"),
        colour = "black"
      )
    )
  ) +

  theme_classic() +

  theme(
    panel.border = element_blank(),
    strip.background = element_blank(),
    panel.spacing = unit(1, "lines"),
    legend.key.size = unit(15, "pt")
  )

print(fig2cde)
