source("src/theme.R")
source("src/robust/ddc_util.R")

ddc_data <- generate_ddc_data()
X_true <- ddc_data$X_true
X_corrupted <- ddc_data$X_corrupted
ddc_res <- ddc_data$ddc_res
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

png(
    filename = output_file,
    width = 3384,
    height = 2250,
    res = 300,
    bg = "white"
)
layout(
    matrix(c(1, 2, 3, 4, 4, 4), nrow = 2, byrow = TRUE),
    widths = c(1190, 1097, 1097),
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
    plot_margins = c(2.5, 4, 3, 1),
    y_label = "Observation"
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
