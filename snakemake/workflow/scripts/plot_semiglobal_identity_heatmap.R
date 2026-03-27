#!/usr/bin/env Rscript

# Load required packages
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(dplyr)
library(ggplot2)
library(tidyr)
library(viridis)
# We'll use RColorBrewer until viridis is available

plot_semiglobal_heatmap <- function(input_file, output_file) {
  # Check if inputs are valid
  if (!file.exists(input_file)) {
    stop("Input file does not exist: ", input_file)
  }

  # Read the data
  cat("Reading data from", input_file, "\n")
  data <- read.table(input_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

  # Display data summary
  cat("Data summary:\n")
  cat("Number of genes:", length(unique(data$gene_name)), "\n")
  cat("Number of species:", length(unique(data$species)), "\n")

  # Check for NAs in the data
  na_count <- sum(is.na(data$semiglobal_identity))
  cat("Number of NA values in semiglobal_identity:", na_count, "\n")
  if(na_count > 0) {
    cat("Warning: NA values found in semiglobal_identity column.\n")
  }

  # Convert to wide format for the heatmap - use semiglobal_identity as the value
  data_wide <- data %>%
    select(gene_name, species, semiglobal_identity) %>%
    # Sort gene names alphabetically
    arrange(gene_name) %>%
    # Create matrix with genes as columns (for transposed heatmap)
    pivot_wider(names_from = gene_name, values_from = semiglobal_identity)

  # Extract the species as row names and remove the species column
  row_names <- data_wide$species
  data_matrix <- as.matrix(data_wide[, -1])
  rownames(data_matrix) <- row_names

  # Get species taxonomic class information from the data
  species_class <- data %>%
    select(species, taxonomy_class = class) %>%
    distinct()

  # Create row annotation for species class
  class_colors <- rainbow(length(unique(species_class$taxonomy_class)), s = 0.7, v = 0.8)
  names(class_colors) <- unique(species_class$taxonomy_class)

  row_anno <- rowAnnotation(
    Class = species_class$taxonomy_class[match(rownames(data_matrix), species_class$species)],
    col = list(Class = class_colors),
    show_annotation_name = TRUE,
    annotation_name_side = "bottom"
  )

  # Also create length_ratio matrix for cell styling
  ratio_wide <- data %>%
    select(gene_name, species, length_ratio) %>%
    # Sort gene names alphabetically to match data_matrix
    arrange(gene_name) %>%
    # Create matrix with genes as columns (for transposed heatmap)
    pivot_wider(names_from = gene_name, values_from = length_ratio)

  # Extract the matrix with same ordering as data_matrix
  ratio_matrix <- as.matrix(ratio_wide[, -1])
  rownames(ratio_matrix) <- ratio_wide$species

  # Create cell function that uses length_ratio for styling
  my_cell_fun <- function(j, i, x, y, width, height, fill) {
    val <- data_matrix[i, j]
    if (!is.na(val)) {
      # Adaptive text color
      rgb_vals <- col2rgb(fill)
      lum <- (0.299 * rgb_vals[1] + 0.587 * rgb_vals[2] + 0.114 * rgb_vals[3]) / 255
      txt_col <- ifelse(lum > 0.5, "black", "white")
      grid.text(
        sprintf("%.0f", val),
        x, y,
        gp = gpar(fontsize = 8, col = txt_col)
      )
    }
    # Border style based on length_ratio
    lr <- ratio_matrix[i, j]
    if (!is.na(lr) && (lr < 0.75 || lr > 1.25)) {
      border_lty <- ifelse(lr < 0.75, "dashed", "solid")
      lwd_val <- ifelse(lr < 0.75, 1.5, 2)
      grid.rect(
        x = x, y = y,
        width = width,
        height = height,
        gp = gpar(
          col = "white",
          fill = NA,
          lwd = lwd_val,
          lty = border_lty
        )
      )
    }
  }

  # Create the heatmap with cell styling
  hm_semiglobal_id <- Heatmap(
    data_matrix,
    name = "% Identity",
    col = viridis(100),
    left_annotation = row_anno,
    cell_fun = my_cell_fun,
    show_row_names = TRUE,
    show_column_names = TRUE,
    column_names_rot = 45,
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 8),
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    row_names_side = "left",
    column_names_side = "top"
  )

  # Save the plot to PDF
  cat("Saving plot to", output_file, "\n")
  pdf(output_file, width = 12, height = 12) # Wider to accommodate more gene columns
  draw(hm_semiglobal_id,
       heatmap_legend_side = "right",
       annotation_legend_side = "right",
       padding = unit(c(10, 10, 10, 10), "mm")
  )
  dev.off()

  cat("Done!\n")
  return(invisible(NULL))
}

# If run directly, check for command line arguments
if (!exists("snakemake")) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2) {
    stop("Usage: Rscript plot_semiglobal_identity_heatmap.R <input_tsv> <output_pdf>")
  }
  plot_semiglobal_heatmap(args[1], args[2])
} else {
  # Called from Snakemake
  plot_semiglobal_heatmap(
    input_file = snakemake@input[[1]],
    output_file = snakemake@output[[1]]
  )
}
