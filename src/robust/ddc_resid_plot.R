source("src/theme.R")
source("src/robust/ddc_util.R")

ddc_data <- generate_ddc_data()
ddc_res <- ddc_data$ddc_res
ddc_residuals <- ddc_res$stdResid
assert_ti_matches_ddc(ddc_res)
Ti_matrix <- matrix(as.numeric(ddc_res$Ti), ncol = 1)

residual_color_limit <- max(abs(ddc_residuals), na.rm = TRUE)
Ti_color_limit <- max(abs(Ti_matrix), na.rm = TRUE)

image_dir <- "src/robust/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/robust/images/ddc_plot_residuals_ti.png"

png(
    filename = output_file,
    width = 1757,
    height = 2250,
    res = 300,
    bg = "white"
)
layout(matrix(seq_len(2), nrow = 1), widths = c(1255, 502))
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
    ddc_residuals,
    "DDC residuals",
    residual_color_limit,
    plot_margins = c(2.5, 4, 3, 1),
    y_label = "Observation"
)
plot_matrix(
    Ti_matrix,
    "Standardized Ti",
    Ti_color_limit,
    x_labels = "Ti",
    plot_margins = c(2.5, 2.7, 3, 2.7),
    y_label = ""
)

dev.off()
message("Saved PNG to ", output_file)
