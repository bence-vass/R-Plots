# 1. Identify noisy cells and calculate cell-wise percentage
is_noisy_cell <- abs(X_diff) > 0
pct_cells <- (sum(is_noisy_cell) / length(is_noisy_cell)) * 100

# 2. Identify noisy rows and calculate row-wise percentage
is_noisy_row <- rowSums(is_noisy_cell) > 0
pct_rows <- (sum(is_noisy_row) / length(is_noisy_row)) * 100

# Expand 1D row logical vector into a matrix matching X_orig dimensions
row_matrix <- matrix(is_noisy_row, nrow = nrow(X_true), ncol = ncol(X_true))
colnames(row_matrix) <- colnames(X_true)

# 3. Render Cell-Wise Contamination Heatmap using existing plot_heatmap()
p_cells <- plot_heatmap(
    mat = is_noisy_cell * 1, # Convert TRUE/FALSE to 1/0
    title = "Contaminated Cells",
    fill_limits = c(0, 1),
    low_color = "white",
    high_color = "black"
) +
    labs(
        y = "Observation",
        caption = sprintf("Cell-Wise Contamination: %.1f%%", pct_cells)
    ) +
    theme(
        legend.position = "none",
        plot.caption = element_text(hjust = 0.5, size = 11, face = "bold")
    )

# 4. Render Row-Wise Contamination Heatmap using existing plot_heatmap()
p_rows <- plot_heatmap(
    mat = row_matrix * 1, # Convert TRUE/FALSE to 1/0
    title = "Contaminated Rows",
    fill_limits = c(0, 1),
    low_color = "white",
    high_color = "black"
) +
    labs(
        y = "",
        caption = sprintf("Row-Wise Contamination: %.1f%%", pct_rows)
    ) +
    theme(
        legend.position = "none",
        plot.caption = element_text(hjust = 0.5, size = 11, face = "bold")
    )

# 5. Combine side-by-side
p_cells + p_rows
