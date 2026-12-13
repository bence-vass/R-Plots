source("src/theme.R")

set.seed(42)
sample_size <- 10
observation <- seq_len(sample_size)

x1 <- rnorm(sample_size, mean = 0, sd = 1)
# X2-X5 follow Xj = aj * X1 + epsilon, with epsilon ~ N(0, 0.25^2).
x2 <- 0.9 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x3 <- 0.8 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x4 <- 0.7 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x5 <- 0.6 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
X_true <- cbind(X1 = x1, X2 = x2, X3 = x3, X4 = x4, X5 = x5)
# Add two isolated cellwise outliers and one outlier across an entire row.
X_corrupted <- X_true
X_corrupted[2, 4] <- 3.5
X_corrupted[4, 3] <- -3.5
X_corrupted[10, ] <- c(3.8, 4.1, 4.4, 3.6, 4.2)

ddc_res <- cellWise::DDC(X_corrupted, DDCpars = list(silent = TRUE))
cellwise_flags <- matrix(
    FALSE,
    nrow = nrow(X_corrupted),
    ncol = ncol(X_corrupted),
    dimnames = dimnames(X_corrupted)
)
cellwise_flags[ddc_res$indcells] <- TRUE
rowwise_flags <- rep(FALSE, nrow(X_corrupted))
if (length(ddc_res$indrows) > 0) {
    rowwise_flags[ddc_res$indrows] <- TRUE
}
shared_color_limit <- max(abs(c(X_corrupted, ddc_res$Ximp)))

image_dir <- "src/robust/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/robust/images/ddc_plot.png"

plot_matrix <- function(
    values,
    panel_title,
    color_limit,
    cellwise_flags = NULL,
    rowwise_flags = NULL,
    x_limits = c(0.5, ncol(values) + 0.5),
    x_labels = parse(text = paste0("X[", seq_len(ncol(values)), "]")),
    plot_margins = par("mar"),
    y_label = ""
) {
    par(mar = plot_margins)
    plot(
        NA,
        NA,
        type = "n",
        main = panel_title,
        xlab = "",
        ylab = y_label,
        xlim = x_limits,
        ylim = c(0.5, nrow(values) + 0.5),
        asp = 1,
        axes = FALSE,
        xaxs = "i",
        yaxs = "i"
    )

    color_lut <- gray.colors(101, start = 1, end = 0)

    for (obs in seq_len(nrow(values))) {
        row_position <- nrow(values) - obs + 1
        for (variable in seq_len(ncol(values))) {
            value <- values[obs, variable]
            relative_value <- abs(value) / color_limit
            color_idx <- round(relative_value * 100) + 1
            is_rowwise <- !is.null(rowwise_flags) && rowwise_flags[obs]
            is_cellwise <- !is.null(cellwise_flags) &&
                cellwise_flags[obs, variable] &&
                !is_rowwise
            is_flagged <- is_cellwise || is_rowwise
            cell_color <- if (is_cellwise) {
                plot_colors$outlier
            } else if (is_rowwise) {
                plot_colors$data_points
            } else {
                color_lut[color_idx]
            }

            rect(
                xleft = variable - 0.5,
                ybottom = row_position - 0.5,
                xright = variable + 0.5,
                ytop = row_position + 0.5,
                col = cell_color,
                border = "gray40",
                lwd = 1
            )
            text(
                x = variable,
                y = row_position,
                labels = sprintf("%.1f", value),
                col = if (is_flagged || relative_value > 0.55) {
                    "white"
                } else {
                    "black"
                },
                cex = 1,
                font = 2
            )
        }
    }

    axis(
        side = 1,
        pos = 0.5,
        at = seq_len(ncol(values)),
        labels = x_labels,
        cex.axis = 1,
        lwd = 0,
        lwd.ticks = 1
    )
    axis(
        side = 2,
        pos = 0.5,
        at = rev(seq_len(nrow(values))),
        labels = seq_len(nrow(values)),
        cex.axis = 1,
        las = 1,
        lwd = 0,
        lwd.ticks = 1
    )
}

png(
    filename = output_file,
    width = 3384,
    height = 2250,
    res = 300,
    bg = "white"
)
layout(
    matrix(c(1, 2, 3, 4, 4, 4), nrow = 2, byrow = TRUE),
    widths = c(5, 5, 5),
    heights = c(7, 0.5)
)
par(
    mar = c(2.5, 4, 3, 1),
    mgp = c(2.2, 0.7, 0),
    cex = 0.95,
    cex.main = 1.2,
    font.main = 2,
    font.axis = 1,
    las = 1
)
plot_matrix(
    X_true,
    "Clean data",
    shared_color_limit,
    plot_margins = c(2.5, 2.5, 3, 1)
)
plot_matrix(
    X_corrupted,
    "Data with outliers",
    shared_color_limit,
    plot_margins = c(2.5, 2.5, 3, 1)
)
plot_matrix(
    ddc_res$Ximp,
    "DDC imputed",
    shared_color_limit,
    cellwise_flags = cellwise_flags,
    rowwise_flags = rowwise_flags,
    plot_margins = c(2.5, 2.5, 3, 1),
    y_label = ""
)
par(mar = c(0, 0, 0, 0))
plot.new()
legend(
    "center",
    legend = c("Cellwise outlier", "Rowwise outlier"),
    fill = c(plot_colors$outlier, plot_colors$data_points),
    horiz = TRUE,
    bty = "n"
)
dev.off()
message("Saved PNG to ", output_file)
