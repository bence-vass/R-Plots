library(ggplot2)
library(patchwork)

source("src/theme.R")

set.seed(42)
sample_size <- 50
trend_intercept <- 2
trend_slope <- 1.5
residual_sd <- 2

x_clean <- runif(sample_size, min = 0, max = 10)
y_clean <- trend_intercept +
    trend_slope * x_clean +
    rnorm(sample_size, mean = 0, sd = residual_sd)

# Add marginal outliers beyond the X range and structural outliers off-trend.
marginal_x <- max(x_clean) + c(2, 3.5)
marginal_y <- min(y_clean) + c(2, 0.75)
structural_x <- max(x_clean) - c(0, 0.75)
structural_y <- min(y_clean) + c(0, 2)

raw_data <- data.frame(
    X1 = c(x_clean, marginal_x, structural_x),
    X2 = c(y_clean, marginal_y, structural_y)
)
raw_ols <- stats::lm(X2 ~ X1, data = raw_data)

ddc_result <- cellWise::DDC(
    as.matrix(raw_data),
    DDCpars = list(silent = TRUE)
)

flagged_cells <- matrix(
    FALSE,
    nrow = nrow(raw_data),
    ncol = ncol(raw_data)
)
if (length(ddc_result$indcells) > 0) {
    flagged_cells[ddc_result$indcells] <- TRUE
}
if (length(ddc_result$indrows) > 0) {
    flagged_cells[ddc_result$indrows, ] <- TRUE
}
flagged_observations <- rowSums(flagged_cells) > 0
if (!any(flagged_observations)) {
    stop("DDC did not flag any observations in the contaminated data.")
}
if (all(flagged_observations)) {
    stop("DDC flagged every observation; cannot estimate an inlier band.")
}

imputed_data <- data.frame(
    X1 = ddc_result$Ximp[, "X1"],
    X2 = ddc_result$Ximp[, "X2"]
)
ddc_ols <- stats::lm(X2 ~ X1, data = imputed_data)
true_trend_label <- sprintf("True trend (slope = %.2f)", trend_slope)
imputed_ols_label <- sprintf(
    "OLS on imputed data (slope = %.2f)",
    unname(stats::coef(ddc_ols)[2])
)
ddc_cutoff <- sqrt(stats::qchisq(ddc_result$DDCpars$tolProb, df = 1))
ddc_y_residual_model <- stats::lm(
    standardized_residual ~ X1 + X2,
    data = data.frame(
        standardized_residual = ddc_result$stdResid[, "X2"],
        raw_data
    )
)
ddc_y_residual_coefficients <- stats::coef(ddc_y_residual_model)
ddc_y_residual_fit_error <- max(
    abs(stats::residuals(ddc_y_residual_model)),
    na.rm = TRUE
)
if (
    any(!is.finite(ddc_y_residual_coefficients)) ||
        !is.finite(ddc_y_residual_fit_error) ||
        ddc_y_residual_fit_error > 1e-8 ||
        abs(ddc_y_residual_coefficients[["X2"]]) <= .Machine$double.eps
) {
    stop("Could not calculate a linear DDC-based X2 residual band.")
}

x_limits <- c(min(x_clean) - 0.5, max(marginal_x) + 1.5)
ddc_band_slope <- -ddc_y_residual_coefficients[["X1"]] /
    ddc_y_residual_coefficients[["X2"]]
ddc_band_limits <- data.frame(
    intercept = (c(-ddc_cutoff, ddc_cutoff) -
        ddc_y_residual_coefficients[["(Intercept)"]]) /
        ddc_y_residual_coefficients[["X2"]],
    slope = rep(unname(ddc_band_slope), 2)
)
ddc_band_y_limits <- unlist(
    lapply(ddc_band_limits$intercept, function(intercept) {
        intercept + ddc_band_slope * x_limits
    })
)
y_limits <- range(c(min(y_clean) - 1, max(y_clean) + 1, ddc_band_y_limits))

flagged_data <- raw_data[flagged_observations, , drop = FALSE]
imputation_segments <- data.frame(
    X1 = flagged_data$X1,
    X2 = flagged_data$X2,
    X1_imputed = imputed_data$X1[flagged_observations],
    X2_imputed = imputed_data$X2[flagged_observations]
)

plot_unmarked <- ggplot() +
    geom_point(
        data = raw_data,
        aes(x = X1, y = X2, colour = "Observed data"),
        shape = plot_point_styles$inlier$shape,
        size = 2
    ) +
    geom_abline(
        aes(
            intercept = trend_intercept,
            slope = trend_slope,
            colour = true_trend_label
        ),
        linewidth = plot_line_styles$trend$linewidth,
        linetype = plot_line_styles$trend$linetype
    ) +
    geom_abline(
        aes(
            intercept = stats::coef(raw_ols)[1],
            slope = stats::coef(raw_ols)[2],
            colour = "OLS on contaminated data"
        ),
        linewidth = plot_line_styles$ols$linewidth,
        linetype = plot_line_styles$ols$linetype
    ) +
    scale_colour_manual(
        name = NULL,
        values = c(
            stats::setNames(plot_point_styles$inlier$colour, "Observed data"),
            stats::setNames(plot_line_styles$trend$colour, true_trend_label),
            stats::setNames(
                plot_line_styles$ols$colour,
                "OLS on contaminated data"
            )
        )
    ) +
    scale_x_continuous(
        breaks = scales::breaks_width(5),
        labels = scales::label_number(accuracy = 1)
    ) +
    scale_y_continuous(
        breaks = scales::breaks_width(5),
        labels = scales::label_number(accuracy = 1)
    ) +
    guides(colour = guide_legend(ncol = 1)) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    labs(
        title = "(a) Raw data and OLS",
        x = expression(X[1]),
        y = expression(X[2])
    ) +
    outlier_plot_theme(margin(2, 20, 2, 40, unit = "pt"))

plot_ddc_flags <- ggplot() +
    geom_abline(
        data = ddc_band_limits,
        aes(
            intercept = intercept,
            slope = slope,
            colour = "DDC 99% X2 limits"
        ),
        linewidth = plot_line_styles$helper$linewidth,
        linetype = plot_line_styles$helper$linetype
    ) +
    geom_abline(
        aes(
            intercept = trend_intercept,
            slope = trend_slope,
            colour = true_trend_label
        ),
        linewidth = plot_line_styles$trend$linewidth,
        linetype = plot_line_styles$trend$linetype
    ) +
    geom_point(
        data = raw_data[!flagged_observations, , drop = FALSE],
        aes(x = X1, y = X2, colour = "Inliers"),
        shape = plot_point_styles$inlier$shape,
        size = 2
    ) +
    geom_point(
        data = flagged_data,
        aes(x = X1, y = X2, colour = "DDC outliers"),
        shape = plot_point_styles$outlier$shape,
        size = 2.8
    ) +
    scale_colour_manual(
        name = NULL,
        breaks = c(
            "Inliers",
            "DDC outliers",
            true_trend_label,
            "DDC 99% X2 limits"
        ),
        values = c(
            stats::setNames(plot_point_styles$inlier$colour, "Inliers"),
            stats::setNames(plot_point_styles$outlier$colour, "DDC outliers"),
            stats::setNames(plot_line_styles$trend$colour, true_trend_label),
            stats::setNames(plot_line_styles$helper$colour, "DDC 99% X2 limits")
        )
    ) +
    scale_x_continuous(
        breaks = scales::breaks_width(5),
        labels = scales::label_number(accuracy = 1)
    ) +
    scale_y_continuous(
        breaks = scales::breaks_width(5),
        labels = scales::label_number(accuracy = 1)
    ) +
    guides(
        colour = guide_legend(
            ncol = 1,
            override.aes = list(
                shape = c(
                    plot_point_styles$inlier$shape,
                    plot_point_styles$outlier$shape,
                    NA,
                    NA
                ),
                linetype = c(
                    NA,
                    NA,
                    plot_line_styles$trend$linetype,
                    plot_line_styles$helper$linetype
                )
            )
        )
    ) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    labs(
        title = "(b) DDC flags and limits",
        x = expression(X[1]),
        y = expression(X[2])
    ) +
    outlier_plot_theme(margin(2, 20, 2, 20, unit = "pt"))

plot_ddc_imputed <- ggplot() +
    geom_segment(
        data = imputation_segments,
        aes(
            x = X1,
            y = X2,
            xend = X1_imputed,
            yend = X2_imputed,
            colour = "Imputation link (red dashed)"
        ),
        linewidth = plot_line_styles$imputation$linewidth,
        linetype = plot_line_styles$imputation$linetype
    ) +
    geom_abline(
        aes(
            intercept = trend_intercept,
            slope = trend_slope,
            colour = true_trend_label
        ),
        linewidth = plot_line_styles$trend$linewidth,
        linetype = plot_line_styles$trend$linetype
    ) +
    geom_abline(
        aes(
            intercept = stats::coef(ddc_ols)[1],
            slope = stats::coef(ddc_ols)[2],
            colour = imputed_ols_label
        ),
        linewidth = plot_line_styles$ols$linewidth,
        linetype = plot_line_styles$ols$linetype
    ) +
    geom_point(
        data = raw_data[!flagged_observations, , drop = FALSE],
        aes(x = X1, y = X2, colour = "Inliers"),
        shape = plot_point_styles$inlier$shape,
        size = 2
    ) +
    geom_point(
        data = flagged_data,
        aes(x = X1, y = X2, colour = "Observed (open)"),
        shape = plot_point_styles$observed_outlier$shape,
        fill = plot_point_styles$observed_outlier$fill,
        stroke = plot_point_styles$observed_outlier$stroke,
        size = 3
    ) +
    geom_point(
        data = imputation_segments,
        aes(x = X1_imputed, y = X2_imputed, colour = "Imputed values"),
        shape = plot_point_styles$imputed$shape,
        fill = plot_point_styles$imputed$fill,
        stroke = plot_point_styles$imputed$stroke,
        size = 2.8
    ) +
    scale_colour_manual(
        name = NULL,
        breaks = c(
            "Inliers",
            "Imputed values",
            true_trend_label,
            imputed_ols_label
        ),
        values = c(
            stats::setNames(plot_point_styles$inlier$colour, "Inliers"),
            stats::setNames(
                plot_point_styles$observed_outlier$colour,
                "Observed (open)"
            ),
            stats::setNames(plot_point_styles$imputed$colour, "Imputed values"),
            stats::setNames(
                plot_line_styles$imputation$colour,
                "Imputation link (red dashed)"
            ),
            stats::setNames(plot_line_styles$trend$colour, true_trend_label),
            stats::setNames(plot_line_styles$ols$colour, imputed_ols_label)
        )
    ) +
    scale_x_continuous(
        breaks = scales::breaks_width(5),
        labels = scales::label_number(accuracy = 1)
    ) +
    scale_y_continuous(
        breaks = scales::breaks_width(5),
        labels = scales::label_number(accuracy = 1)
    ) +
    guides(
        colour = guide_legend(
            ncol = 1,
            override.aes = list(
                shape = c(
                    plot_point_styles$inlier$shape,
                    plot_point_styles$imputed$shape,
                    NA,
                    NA
                ),
                fill = c(
                    NA,
                    plot_point_styles$imputed$fill,
                    NA,
                    NA
                ),
                linetype = c(
                    NA,
                    NA,
                    plot_line_styles$trend$linetype,
                    plot_line_styles$ols$linetype
                )
            )
        )
    ) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    labs(
        title = "(c) DDC imputation and OLS",
        x = expression(X[1]),
        y = expression(X[2])
    ) +
    outlier_plot_theme(margin(2, 40, 2, 20, unit = "pt"))

outlier_figure <- plot_unmarked +
    plot_ddc_flags +
    plot_ddc_imputed +
    plot_layout(ncol = 3)

image_dir <- "src/robust/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/robust/images/ddc_ols_outliers.png"
ggsave(
    filename = output_file,
    plot = outlier_figure,
    width = 15,
    height = 5.2,
    units = "in",
    dpi = 300,
    bg = "white"
)
message("Saved PNG to ", output_file)
