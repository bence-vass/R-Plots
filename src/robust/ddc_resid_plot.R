source("src/theme.R")

set.seed(42)
sample_size <- 10

x1 <- rnorm(sample_size, mean = 0, sd = 1)
x2 <- 0.9 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x3 <- 0.8 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x4 <- 0.7 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x5 <- 0.6 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
X_true <- cbind(X1 = x1, X2 = x2, X3 = x3, X4 = x4, X5 = x5)
X_corrupted <- X_true
X_corrupted[2, 4] <- 3.5
X_corrupted[4, 3] <- -3.5
X_corrupted[10, ] <- c(3.8, 4.1, 4.4, 3.6, 4.2)

ddc_res <- cellWise::DDC(X_corrupted, DDCpars = list(silent = TRUE))
ddc_residuals <- ddc_res$stdResid
Ti_raw <- rowMeans(stats::pchisq(ddc_residuals^2, df = 1), na.rm = TRUE)
# Under normal inliers, pchisq(Z^2, 1) is uniform with mean 0.5; subtracting
# this centers the mean CDF score at zero, matching DDC's raw Ti.
Ti_standardized <- (Ti_raw - 0.5 - ddc_res$medTi) / ddc_res$madTi
Ti_comparison <- cbind(
    DDC = as.numeric(ddc_res$Ti),
    Standardized = Ti_standardized,
    Raw_CDF = Ti_raw
)

residual_color_limit <- max(abs(ddc_residuals), na.rm = TRUE)
Ti_color_limit <- max(abs(Ti_comparison), na.rm = TRUE)

image_dir <- "src/robust/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/robust/images/ddc_plot_residuals_ti.png"

plot_matrix <- function(
    values,
    panel_title,
    color_limit,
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
            cell_color <- color_lut[color_idx]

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
                col = if (relative_value > 0.55) "white" else "black",
                cex = 1.1,
                font = 2
            )
        }
    }

    axis(
        side = 1,
        pos = 0.5,
        at = seq_len(ncol(values)),
        labels = x_labels,
        lwd = 0,
        lwd.ticks = 1
    )
    axis(
        side = 2,
        pos = 0.5,
        at = rev(seq_len(nrow(values))),
        labels = seq_len(nrow(values)),
        cex.axis = 0.8,
        las = 1,
        lwd = 0,
        lwd.ticks = 1
    )
}

png(
    filename = output_file,
    width = 2144,
    height = 2100,
    res = 300,
    bg = "white"
)
layout(matrix(seq_len(2), nrow = 1), widths = c(5, 4.5))
par(
    mar = c(2.5, 4, 3, 1),
    mgp = c(2.2, 0.7, 0),
    las = 1
)
plot_matrix(
    ddc_residuals,
    "DDC residuals",
    residual_color_limit,
    plot_margins = c(2.5, 2.5, 3, 1),
    y_label = ""
)
plot_matrix(
    Ti_comparison,
    "Ti comparison",
    Ti_color_limit,
    x_labels = c("DDC", "Std.", "Raw"),
    plot_margins = c(2.5, 2.5, 3, 1),
    y_label = ""
)

dev.off()
message("Saved PNG to ", output_file)
