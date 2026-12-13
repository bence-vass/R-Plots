library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

HEATMAP_FILL_LOW  <- "blue"   # Negative values
HEATMAP_FILL_MID  <- "white"  # Zero
HEATMAP_FILL_HIGH <- "red"    # Positive values
GRID_COLOR        <- "grey80"
GRID_LINE_WIDTH   <- 0.2

MIN_MAX_C <- "grey50"
Q1_Q3_C   <- "grey30"
MEAN_C    <- "black"
SD_C      <- "black"


#' Create a Feature-Observation Heatmap (ggplot2 / patchwork compatible)
#'
#' Reshapes a matrix into long format and renders a tile heatmap. Uses a diverging
#' color gradient (Blue -> White -> Red) with a zero midpoint.
#'
#' @param mat Numeric matrix or data frame to visualize.
#' @param title Character string for plot title (default = "Heatmap").
#' @param fill_limits 2-element numeric vector c(min, max) for scaling color limits across multiple plots.
#' @param low_color Color string for negative values (default = HEATMAP_FILL_LOW / "blue").
#' @param mid_color Color string for zero midpoint (default = HEATMAP_FILL_MID / "white").
#' @param high_color Color string for positive values (default = HEATMAP_FILL_HIGH / "red").
#' @param grid_color Color string for tile border lines (default = GRID_COLOR).
#' @param grid_width Numeric width for tile border lines (default = GRID_LINE_WIDTH).
#'
#' @return A ggplot object ready for rendering or patchwork layout.
#' ==========================================================================================================
plot_heatmap <- function(
    mat, 
    title = "Heatmap", 
    fill_limits = NULL,
    low_color = HEATMAP_FILL_LOW,
    mid_color = HEATMAP_FILL_MID,
    high_color = HEATMAP_FILL_HIGH,
    grid_color = GRID_COLOR,
    grid_width = GRID_LINE_WIDTH
) {
  
  # --- 1. Reshape matrix input to long format ---
  df <- as.data.frame(mat)
  
  # Assign default column names if non-existent
  if (is.null(colnames(mat))) {
    colnames(df) <- paste0("V", 1:ncol(df))
  }
  cnames <- colnames(df)
  
  # Pivot to long format while preserving feature column order
  df_long <- df %>%
    mutate(Observation = row_number()) %>%
    pivot_longer(cols = -Observation, names_to = "Feature", values_to = "Value") %>%
    mutate(Feature = factor(Feature, levels = cnames))
  
  # Compute local min/max fill limits if none provided
  if (is.null(fill_limits)) {
    fill_limits <- range(df_long$Value, na.rm = TRUE)
  }
  
  # --- 2. Construct ggplot heatmap with diverging scale ---
  p <- ggplot(df_long, aes(x = Feature, y = Observation, fill = Value)) +
    geom_tile(color = grid_color, linewidth = grid_width) +
    scale_fill_gradient2(
      low = low_color,
      mid = mid_color,
      high = high_color,
      midpoint = 0,
      limits = fill_limits
    ) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(title = title, x = "Feature", y = "Observation") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank()
    )
  
  return(p)
}

#' Plot Accuracy Summary across Dataset Conditions
#'
#' @param summary_df Data frame containing Relation, Clean, Corrupted (and optional Imputed) columns.
#' @param sample_size Integer sample size used in the simulation.
#' @param repetition The number of repetition of the simulation.
#'
#' @return A ggplot object.
#' ==========================================================================================================
plot_simulation_accuracy <- function(summary_df, sample_size, repetitions) {
  
  # Pivot all numeric columns (Clean, Corrupted, Imputed) into long format
  plot_df <- pivot_longer(
    summary_df,
    cols      = where(is.numeric),
    names_to  = "Data_Type",
    values_to = "Accuracy"
  )
  
  # Ensure Relation retains its given row order on the x-axis
  plot_df$Relation <- factor(plot_df$Relation, levels = unique(summary_df$Relation))
  
  # Palette supporting Clean, Corrupted, and Imputed conditions
  color_palette <- c(
    "Clean"     = "#2b5c8f",
    "Corrupted" = "#d95f02",
    "Imputed"   = "#7570b3"
  )
  
  ggplot(plot_df, aes(x = Relation, y = Accuracy, fill = Data_Type)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    geom_text(
      aes(label = paste0(round(Accuracy, 1), "%")),
      position = position_dodge(width = 0.8),
      vjust = -0.5,
      size = 3.5,
      fontface = "bold"
    ) +
    scale_y_continuous(limits = c(0, 115), breaks = seq(0, 100, 20)) +
    scale_fill_manual(values = color_palette) +
    labs(
      title    = paste0("Gridded Chi-Squared Test Accuracy (N = ", sample_size, ", REP = ", repetitions, ")"),
      subtitle = "Comparing performance across dataset conditions and functional relations",
      x        = "Functional Relationship",
      y        = "Accuracy (%)",
      fill     = "Data Status"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title         = element_text(face = "bold", size = 14),
      axis.text.x        = element_text(angle = 20, hjust = 1, face = "bold"),
      legend.position    = "top",
      panel.grid.major.x = element_blank()
    )
}