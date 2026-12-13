generate_ddc_data <- function(sample_size = 10, seed = 42) {
    set.seed(seed)

    x1 <- rnorm(sample_size, mean = 0, sd = 1)
    # X2-X5 follow Xj = aj * X1 + epsilon, with epsilon ~ N(0, 0.25^2).
    x2 <- 0.9 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
    x3 <- 0.8 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
    x4 <- 0.7 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
    x5 <- 0.6 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
    X_true <- cbind(X1 = x1, X2 = x2, X3 = x3, X4 = x4, X5 = x5)

    # Two isolated cellwise outliers and one outlier across an entire row.
    X_corrupted <- X_true
    X_corrupted[2, 4] <- 3.5
    X_corrupted[4, 3] <- -3.5
    X_corrupted[10, ] <- c(3.8, 4.1, 4.4, 3.6, 4.2)

    ddc_res <- cellWise::DDC(X_corrupted, DDCpars = list(silent = TRUE))

    list(X_true = X_true, X_corrupted = X_corrupted, ddc_res = ddc_res)
}

assert_ti_matches_ddc <- function(ddc_res, tolerance = 1e-8) {
    Ti_raw <- rowMeans(
        stats::pchisq(ddc_res$stdResid^2, df = 1),
        na.rm = TRUE
    )
    # Under normal inliers, pchisq(Z^2, 1) is uniform with mean 0.5; subtracting
    # this centers the mean CDF score at zero, matching DDC's raw Ti.
    Ti_standardized <- (Ti_raw - 0.5 - ddc_res$medTi) / ddc_res$madTi
    ddc_ti <- as.numeric(ddc_res$Ti)
    ti_standardized <- as.numeric(Ti_standardized)
    distance <- abs(ti_standardized - ddc_ti)
    if (anyNA(distance) || any(distance > tolerance)) {
        bad <- which(is.na(distance) | distance > tolerance)
        stop(
            "Standardized Ti differs from ddc_res$Ti (tolerance ",
            tolerance,
            ") at observation(s): ",
            paste(bad, collapse = ", "),
            "; max distance = ",
            max(distance, na.rm = TRUE)
        )
    }
    invisible(TRUE)
}

plot_matrix <- function(
    values,
    panel_title,
    color_limit,
    cellwise_flags = NULL,
    rowwise_flags = NULL,
    x_limits = c(0.5, ncol(values) + 0.5),
    x_labels = parse(text = paste0("X[", seq_len(ncol(values)), "]")),
    plot_margins = par("mar"),
    y_label = "",
    text_cex = 1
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
                cex = text_cex,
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
        las = 1,
        lwd = 0,
        lwd.ticks = 1
    )
}
