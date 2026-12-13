library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
source("src/theme.R")

plot_heatmap <- function(
    mat,
    title = "Heatmap",
    fill_limits = NULL,
    low_color = "blue",
    mid_color = "white",
    high_color = "red",
    grid_color = "grey80",
    grid_width = 0.2
) {
    df <- as.data.frame(mat)
    if (is.null(colnames(mat))) {
        colnames(df) <- paste0("V", seq_len(ncol(df)))
    }
    cnames <- colnames(df)

    df_long <- df %>%
        mutate(Observation = row_number()) %>%
        pivot_longer(
            cols = -Observation,
            names_to = "Feature",
            values_to = "Value"
        ) %>%
        mutate(Feature = factor(Feature, levels = cnames))

    if (is.null(fill_limits)) {
        fill_limits <- range(df_long$Value, na.rm = TRUE)
    }

    ggplot(df_long, aes(x = Feature, y = Observation, fill = Value)) +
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
}

# 0. Generate data
set.seed(42)
n <- 50
p <- 10
X_true <- matrix(rnorm(n * p), nrow = n, ncol = p)
colnames(X_true) <- paste0("X", seq_len(p))
X_diff <- matrix(0, nrow = n, ncol = p, dimnames = dimnames(X_true))
is_bad <- sample(n * p, round(n * p * 0.10))
X_diff[is_bad] <- 5 * sample(c(-1, 1), length(is_bad), replace = TRUE)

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

# 5. Combine side-by-side and save
image_dir <- "src/robust/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/robust/images/contamination.png"

p_combined <- p_cells + p_rows
ggsave(
    output_file,
    p_combined,
    width = 1800,
    height = 2400,
    units = "px",
    dpi = 300,
    bg = "white"
)
message("Saved PNG to ", output_file)
