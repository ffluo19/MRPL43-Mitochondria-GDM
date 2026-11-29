#!/usr/bin/env Rscript

# PheWAS visualization for AZ PheWAS Portal results.
# Run this script from the folder containing the two input CSV files:
#   Rscript PheWAS_visualization.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

# ---------------------------------------------------------------------------
# User settings
# ---------------------------------------------------------------------------

P_THRESHOLD <- 2e-9
PLOT_TITLE_GENE <- "MRPL43"

# Keep both filters NULL to plot all records.
# Examples:
# FILTER_ANCESTRY <- "European"
# FILTER_MODEL <- c("UR", "URmtr")
FILTER_ANCESTRY <- NULL
FILTER_MODEL <- NULL

OUTPUT_PREFIX <- "MRPL43_PheWAS_2e-9"
OUTPUT_WIDTH_IN <- 11.8
OUTPUT_HEIGHT_IN <- 9.8
OUTPUT_DPI <- 300

# ---------------------------------------------------------------------------
# Input files and category mapping
# ---------------------------------------------------------------------------

find_one_file <- function(pattern) {
  files <- list.files(
    path = ".",
    pattern = pattern,
    full.names = TRUE,
    ignore.case = TRUE
  )
  if (length(files) == 0) {
    stop("No file matching pattern: ", pattern, call. = FALSE)
  }
  if (length(files) > 1) {
    stop(
      "More than one file matches pattern '", pattern, "': ",
      paste(basename(files), collapse = ", "),
      ". Keep only one file or set the path explicitly.",
      call. = FALSE
    )
  }
  files[[1]]
}

binary_file <- find_one_file("^MRPL43_binary_.*PheWAS_Portal\\.csv$")
continuous_file <- find_one_file("^MRPL43_cont_.*PheWAS_Portal\\.csv$")

read_portal_csv <- function(path) {
  read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8-BOM"
  )
}

binary_raw <- read_portal_csv(binary_file)
continuous_raw <- read_portal_csv(continuous_file)

category_map <- c(
  "Chapter I Certain infectious and parasitic diseases" = "Blood/Immune",
  "Chapter III Diseases of the blood and blood-forming organs and certain disorders involving the immune mechanism" = "Blood/Immune",
  "Chapter IX Diseases of the circulatory system" = "Cardiovascular",
  "Chapter XVII Congenital malformations deformations and chromosomal abnormalities" = "Congenital",
  "Chapter XI Diseases of the digestive system" = "Digestive",
  "Chapter VIII Diseases of the ear and mastoid process" = "Ear",
  "Chapter IV Endocrine nutritional and metabolic diseases" = "Endocrine/Metabolic",
  "Chapter VII Diseases of the eye and adnexa" = "Eye",
  "Chapter XXI Factors influencing health status and contact with health services" = "Health services",
  "Chapter XVIII Symptoms signs and abnormal clinical and laboratory findings not elsewhere classified" = "Lab findings",
  "Chapter V Mental and behavioural disorders" = "Mental",
  "Chapter XIII Diseases of the musculoskeletal system and connective tissue" = "Musculoskeletal",
  "Chapter II Neoplasms" = "Neoplasms",
  "Chapter VI Diseases of the nervous system" = "Nervous",
  "Chapter XV Pregnancy childbirth and the puerperium" = "Pregnancy",
  "Chapter X Diseases of the respiratory system" = "Respiratory",
  "Chapter XII Diseases of the skin and subcutaneous tissue" = "Skin",
  "Chapter XIV Diseases of the genitourinary system" = "Urinary/Renal",
  "Chapter XXII Codes for special purposes" = "Other",
  "Proteomics" = "Proteomics",
  "NMR Metabolomics" = "NMR Metabolomics",
  "Other" = "Other"
)

category_order <- c(
  "Blood/Immune",
  "Cardiovascular",
  "Congenital",
  "Digestive",
  "Ear",
  "Endocrine/Metabolic",
  "Eye",
  "Health services",
  "Lab findings",
  "Mental",
  "Musculoskeletal",
  "Neoplasms",
  "Nervous",
  "Pregnancy",
  "Respiratory",
  "Skin",
  "Urinary/Renal",
  "Proteomics",
  "NMR Metabolomics",
  "Other"
)

category_colors <- c(
  "Blood/Immune" = "#2C7FB8",
  "Cardiovascular" = "#D7191C",
  "Congenital" = "#2CA25F",
  "Digestive" = "#3D3D3D",
  "Ear" = "#E76F9F",
  "Endocrine/Metabolic" = "#7A1F5A",
  "Eye" = "#F2B705",
  "Health services" = "#6BAED6",
  "Lab findings" = "#A6761D",
  "Mental" = "#008C95",
  "Musculoskeletal" = "#E66101",
  "Neoplasms" = "#C51B7D",
  "Nervous" = "#7FBC41",
  "Pregnancy" = "#F1A6C4",
  "Respiratory" = "#005A32",
  "Skin" = "#8C510A",
  "Urinary/Renal" = "#8C2D8C",
  "Proteomics" = "#084594",
  "NMR Metabolomics" = "#00C2C7",
  "Other" = "#737373"
)

map_category <- function(x) {
  mapped <- unname(category_map[as.character(x)])
  mapped[is.na(mapped)] <- "Other"
  factor(mapped, levels = category_order)
}

apply_optional_filters <- function(data) {
  if (!is.null(FILTER_ANCESTRY)) {
    data <- data %>%
      filter(.data[["Ancestry"]] %in% FILTER_ANCESTRY)
  }
  if (!is.null(FILTER_MODEL)) {
    data <- data %>%
      filter(.data[["Collapsing model"]] %in% FILTER_MODEL)
  }
  data
}

assign_category_x <- function(data, gap_scale = 0.006) {
  counts <- data %>%
    count(category, .drop = FALSE)

  gap <- max(10, round(nrow(data) * gap_scale))
  starts <- numeric(length(category_order))
  names(starts) <- category_order
  running_start <- 0

  for (category_name in category_order) {
    starts[[category_name]] <- running_start
    count_i <- counts$n[match(category_name, counts$category)]
    running_start <- running_start + count_i + gap
  }

  data %>%
    group_by(category) %>%
    mutate(
      x = starts[[as.character(first(category))]] + row_number()
    ) %>%
    ungroup() %>%
    mutate(
      x = x + stats::runif(n(), -0.25, 0.25)
    )
}

# ---------------------------------------------------------------------------
# Prepare plotting data
# ---------------------------------------------------------------------------

binary_data <- binary_raw %>%
  apply_optional_filters() %>%
  mutate(
    category = map_category(.data[["Phenotypic category"]]),
    p_value = suppressWarnings(as.numeric(.data[["P value"]])),
    odds_ratio = suppressWarnings(as.numeric(.data[["Odds ratio"]])),
    neg_log10_p = -log10(p_value),
    direction = case_when(
      is.na(odds_ratio) ~ "OR unavailable",
      odds_ratio > 1 ~ "OR > 1",
      odds_ratio < 1 ~ "OR < 1",
      TRUE ~ "OR unavailable"
    ),
    direction = factor(
      direction,
      levels = c("OR > 1", "OR < 1", "OR unavailable")
    )
  ) %>%
  filter(
    is.finite(neg_log10_p),
    !is.na(category)
  ) %>%
  arrange(category, .data[["Phenotype"]], .data[["Ancestry"]], .data[["Collapsing model"]]) %>%
  assign_category_x()

continuous_data <- continuous_raw %>%
  apply_optional_filters() %>%
  mutate(
    category = map_category(.data[["Phenotypic category"]]),
    p_value = suppressWarnings(as.numeric(.data[["P value"]])),
    effect_size = suppressWarnings(as.numeric(.data[["Effect size"]])),
    neg_log10_p = -log10(p_value),
    direction = case_when(
      effect_size > 0 ~ "Effect size > 0",
      effect_size < 0 ~ "Effect size < 0",
      TRUE ~ "Effect size = 0"
    ),
    direction = factor(
      direction,
      levels = c("Effect size > 0", "Effect size < 0", "Effect size = 0")
    )
  ) %>%
  filter(
    is.finite(neg_log10_p),
    !is.na(category)
  ) %>%
  arrange(category, .data[["Phenotype"]], .data[["Ancestry"]], .data[["Collapsing model"]]) %>%
  assign_category_x()

if (nrow(binary_data) == 0 || nrow(continuous_data) == 0) {
  stop("No data remain after filtering. Check FILTER_ANCESTRY and FILTER_MODEL.")
}

threshold_y <- -log10(P_THRESHOLD)

# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

make_phewas_plot <- function(
    data,
    title_text,
    shape_values,
    shape_breaks,
    point_size = 0.85) {
  y_max <- max(9.5, max(data$neg_log10_p, na.rm = TRUE) * 1.05)
  y_breaks <- seq(0, floor(y_max), by = 2)
  observed_categories <- category_order[
    category_order %in% unique(as.character(data$category))
  ]

  ggplot(
    data,
    aes(
      x = x,
      y = neg_log10_p,
      colour = category,
      shape = direction
    )
  ) +
    geom_hline(
      yintercept = threshold_y,
      linetype = "dashed",
      linewidth = 0.55,
      colour = "#9E2A2B"
    ) +
    geom_point(
      size = point_size,
      stroke = 0.28,
      alpha = 0.95
    ) +
    scale_colour_manual(
      values = category_colors,
      limits = observed_categories,
      drop = TRUE,
      guide = guide_legend(
        ncol = 2,
        byrow = FALSE,
        override.aes = list(
          shape = 16,
          size = 2.6,
          alpha = 1,
          stroke = 0
        )
      )
    ) +
    scale_shape_manual(
      values = shape_values,
      breaks = shape_breaks,
      drop = FALSE,
      guide = guide_legend(
        ncol = 1,
        byrow = TRUE,
        override.aes = list(
          colour = "black",
          size = 2.6,
          stroke = 0.45,
          alpha = 1
        )
      )
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.005, 0.005))) +
    scale_y_continuous(
      limits = c(0, y_max),
      breaks = y_breaks,
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = title_text,
      x = NULL,
      y = expression(-log[10](P~value))
    ) +
    theme_bw(base_size = 12, base_family = "sans") +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.55
      ),
      axis.line = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_text(colour = "black", size = 11),
      axis.title.y = element_text(
        colour = "black",
        size = 13,
        margin = margin(r = 8)
      ),
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 16,
        margin = margin(b = 4)
      ),
      legend.position = "right",
      legend.title = element_blank(),
      legend.text = element_text(size = 11, colour = "black"),
      legend.key = element_blank(),
      legend.key.height = grid::unit(0.82, "lines"),
      legend.key.width = grid::unit(0.9, "lines"),
      legend.spacing.y = grid::unit(0.03, "cm"),
      legend.box.spacing = grid::unit(0.18, "cm"),
      legend.margin = margin(l = 5, r = 0, t = 0, b = 0),
      plot.margin = margin(t = 4, r = 0, b = 4, l = 6)
    )
}

binary_title <- bquote(
  "Binary traits PheWAS association with " * italic(.(PLOT_TITLE_GENE))
)

continuous_title <- bquote(
  "Continuous traits PheWAS association with " * italic(.(PLOT_TITLE_GENE))
)

binary_plot <- make_phewas_plot(
  data = binary_data,
  title_text = binary_title,
  shape_values = c(
    "OR > 1" = 2,
    "OR < 1" = 6,
    "OR unavailable" = 1
  ),
  shape_breaks = c("OR > 1", "OR < 1", "OR unavailable"),
  point_size = 0.7
)

continuous_plot <- make_phewas_plot(
  data = continuous_data,
  title_text = continuous_title,
  shape_values = c(
    "Effect size > 0" = 2,
    "Effect size < 0" = 6,
    "Effect size = 0" = 1
  ),
  shape_breaks = c("Effect size > 0", "Effect size < 0"),
  point_size = 0.7
)

combined_plot <- binary_plot / continuous_plot +
  plot_layout(heights = c(1, 1))

# ---------------------------------------------------------------------------
# Save output and summarize
# ---------------------------------------------------------------------------

png_file <- paste0(OUTPUT_PREFIX, ".png")
pdf_file <- paste0(OUTPUT_PREFIX, ".pdf")

# The Cairo PNG device is reliable with non-ASCII folder names on Windows.
grDevices::png(
  filename = png_file,
  width = OUTPUT_WIDTH_IN,
  height = OUTPUT_HEIGHT_IN,
  units = "in",
  res = OUTPUT_DPI,
  type = "cairo",
  bg = "white"
)
print(combined_plot)
invisible(grDevices::dev.off())

ggsave(
  filename = pdf_file,
  plot = combined_plot,
  width = OUTPUT_WIDTH_IN,
  height = OUTPUT_HEIGHT_IN,
  bg = "white",
  device = grDevices::cairo_pdf
)

message("Input binary file: ", normalizePath(binary_file))
message("Input continuous file: ", normalizePath(continuous_file))
message(
  "Binary records plotted: ", nrow(binary_data),
  "; P < ", P_THRESHOLD, ": ",
  sum(binary_data$p_value < P_THRESHOLD, na.rm = TRUE)
)
message(
  "Continuous records plotted: ", nrow(continuous_data),
  "; P < ", P_THRESHOLD, ": ",
  sum(continuous_data$p_value < P_THRESHOLD, na.rm = TRUE)
)
message("Saved: ", normalizePath(png_file))
message("Saved: ", normalizePath(pdf_file))
