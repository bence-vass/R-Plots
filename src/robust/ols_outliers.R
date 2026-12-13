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

# X1 is outside its range while X2 remains within its range.
marginal_x <- max(x_clean) + c(2, 3.5)
marginal_y <- min(y_clean) + c(2, 0.75)
# Both coordinates remain within range, but violate the linear relationship.
structural_x <- max(x_clean) - c(0, 0.75)
structural_y <- min(y_clean) + c(0, 2)

x_marginal <- c(x_clean, marginal_x)
y_marginal <- c(y_clean, marginal_y)
x_structural <- c(x_clean, structural_x)
y_structural <- c(y_clean, structural_y)

marginal_fit <- lm(y_marginal ~ x_marginal)
structural_fit <- lm(y_structural ~ x_structural)

x_limits <- c(min(x_clean) - 0.5, max(marginal_x) + 1.5)
y_limits <- c(min(y_clean) - 1, max(y_clean) + 1)

image_dir <- "src/robust/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/robust/images/ols_outliers.png"

add_marginal_boundaries <- function() {
    # The rectangle marks the clean observations' marginal X and Y ranges.
    abline(
        v = range(x_clean),
        h = range(y_clean),
        col = plot_line_styles$helper$colour,
        lwd = plot_line_styles$helper$lwd,
        lty = plot_line_styles$helper$linetype
    )
}

png(
    filename = output_file,
    width = 3000,
    height = 3000,
    res = 300,
    bg = "white"
)
par(
    mfrow = c(2, 2),
    bg = "white",
    mar = c(4.5, 4.5, 3.5, 1),
    pty = "s",
    mgp = c(2.6, 0.8, 0),
    cex = 0.95,
    las = 1,
    lwd = 0.8
)

plot(
    x_clean,
    y_clean,
    type = "n",
    main = "(a) Marginal outliers",
    xlab = expression(X[1]),
    ylab = expression(X[2]),
    xlim = x_limits,
    ylim = y_limits
)
grid(col = plot_colors$grid, lty = 1, lwd = 0.8)
add_marginal_boundaries()
abline(
    a = trend_intercept,
    b = trend_slope,
    col = plot_line_styles$trend$colour,
    lwd = plot_line_styles$trend$lwd,
    lty = plot_line_styles$trend$linetype
)
points(
    x_clean,
    y_clean,
    pch = plot_point_styles$inlier$shape,
    col = plot_point_styles$inlier$colour
)
points(
    marginal_x,
    marginal_y,
    pch = plot_point_styles$outlier$shape,
    col = plot_point_styles$outlier$colour,
    cex = 1.3
)
outlier_legend(
    legend = c(
        "Original observations",
        "Marginal outliers",
        "X/Y limits (dashed)",
        sprintf("Trend (black solid; slope = %.1f)", trend_slope)
    ),
    col = c(
        plot_point_styles$inlier$colour,
        plot_point_styles$outlier$colour,
        plot_line_styles$helper$colour,
        plot_line_styles$trend$colour
    ),
    pch = c(
        plot_point_styles$inlier$shape,
        plot_point_styles$outlier$shape,
        NA,
        NA
    ),
    lty = c(
        NA,
        NA,
        plot_line_styles$helper$linetype,
        plot_line_styles$trend$linetype
    ),
    lwd = c(
        NA,
        NA,
        plot_line_styles$helper$lwd,
        plot_line_styles$trend$lwd
    ),
)

plot(
    x_marginal,
    y_marginal,
    type = "n",
    main = "(b) Marginal outliers distort OLS",
    xlab = expression(X[1]),
    ylab = expression(X[2]),
    xlim = x_limits,
    ylim = y_limits
)
grid(col = plot_colors$grid, lty = 1, lwd = 0.8)
add_marginal_boundaries()
abline(
    a = trend_intercept,
    b = trend_slope,
    col = plot_line_styles$trend$colour,
    lwd = plot_line_styles$trend$lwd,
    lty = plot_line_styles$trend$linetype
)
abline(
    marginal_fit,
    col = plot_line_styles$ols$colour,
    lwd = plot_line_styles$ols$lwd,
    lty = plot_line_styles$ols$linetype
)
points(
    x_clean,
    y_clean,
    pch = plot_point_styles$inlier$shape,
    col = plot_point_styles$inlier$colour
)
points(
    marginal_x,
    marginal_y,
    pch = plot_point_styles$outlier$shape,
    col = plot_point_styles$outlier$colour,
    cex = 1.3
)
outlier_legend(
    legend = c(
        "Original observations",
        "Marginal outliers",
        "X/Y limits (dashed)",
        sprintf("Trend (black solid; slope = %.1f)", trend_slope),
        sprintf("OLS (red solid; slope = %.2f)", coef(marginal_fit)[2])
    ),
    col = c(
        plot_point_styles$inlier$colour,
        plot_point_styles$outlier$colour,
        plot_line_styles$helper$colour,
        plot_line_styles$trend$colour,
        plot_line_styles$ols$colour
    ),
    pch = c(
        plot_point_styles$inlier$shape,
        plot_point_styles$outlier$shape,
        NA,
        NA,
        NA
    ),
    lty = c(
        NA,
        NA,
        plot_line_styles$helper$linetype,
        plot_line_styles$trend$linetype,
        plot_line_styles$ols$linetype
    ),
    lwd = c(
        NA,
        NA,
        plot_line_styles$helper$lwd,
        plot_line_styles$trend$lwd,
        plot_line_styles$ols$lwd
    ),
)

plot(
    x_clean,
    y_clean,
    type = "n",
    main = "(c) Structural outliers",
    xlab = expression(X[1]),
    ylab = expression(X[2]),
    xlim = x_limits,
    ylim = y_limits
)
grid(col = plot_colors$grid, lty = 1, lwd = 0.8)
add_marginal_boundaries()
abline(
    a = trend_intercept,
    b = trend_slope,
    col = plot_line_styles$trend$colour,
    lwd = plot_line_styles$trend$lwd,
    lty = plot_line_styles$trend$linetype
)
points(
    x_clean,
    y_clean,
    pch = plot_point_styles$inlier$shape,
    col = plot_point_styles$inlier$colour
)
points(
    structural_x,
    structural_y,
    pch = plot_point_styles$outlier$shape,
    col = plot_point_styles$outlier$colour,
    cex = 1.3
)
outlier_legend(
    legend = c(
        "Original observations",
        "Structural outliers",
        "X/Y limits (dashed)",
        sprintf("Trend (black solid; slope = %.1f)", trend_slope)
    ),
    col = c(
        plot_point_styles$inlier$colour,
        plot_point_styles$outlier$colour,
        plot_line_styles$helper$colour,
        plot_line_styles$trend$colour
    ),
    pch = c(
        plot_point_styles$inlier$shape,
        plot_point_styles$outlier$shape,
        NA,
        NA
    ),
    lty = c(
        NA,
        NA,
        plot_line_styles$helper$linetype,
        plot_line_styles$trend$linetype
    ),
    lwd = c(
        NA,
        NA,
        plot_line_styles$helper$lwd,
        plot_line_styles$trend$lwd
    ),
)

plot(
    x_structural,
    y_structural,
    type = "n",
    main = "(d) Structural outliers distort OLS",
    xlab = expression(X[1]),
    ylab = expression(X[2]),
    xlim = x_limits,
    ylim = y_limits
)
grid(col = plot_colors$grid, lty = 1, lwd = 0.8)
add_marginal_boundaries()
abline(
    a = trend_intercept,
    b = trend_slope,
    col = plot_line_styles$trend$colour,
    lwd = plot_line_styles$trend$lwd,
    lty = plot_line_styles$trend$linetype
)
abline(
    structural_fit,
    col = plot_line_styles$ols$colour,
    lwd = plot_line_styles$ols$lwd,
    lty = plot_line_styles$ols$linetype
)
points(
    x_clean,
    y_clean,
    pch = plot_point_styles$inlier$shape,
    col = plot_point_styles$inlier$colour
)
points(
    structural_x,
    structural_y,
    pch = plot_point_styles$outlier$shape,
    col = plot_point_styles$outlier$colour,
    cex = 1.3
)
outlier_legend(
    legend = c(
        "Original observations",
        "Structural outliers",
        "X/Y limits (dashed)",
        sprintf("Trend (black solid; slope = %.1f)", trend_slope),
        sprintf("OLS (red solid; slope = %.2f)", coef(structural_fit)[2])
    ),
    col = c(
        plot_point_styles$inlier$colour,
        plot_point_styles$outlier$colour,
        plot_line_styles$helper$colour,
        plot_line_styles$trend$colour,
        plot_line_styles$ols$colour
    ),
    pch = c(
        plot_point_styles$inlier$shape,
        plot_point_styles$outlier$shape,
        NA,
        NA,
        NA
    ),
    lty = c(
        NA,
        NA,
        plot_line_styles$helper$linetype,
        plot_line_styles$trend$linetype,
        plot_line_styles$ols$linetype
    ),
    lwd = c(
        NA,
        NA,
        plot_line_styles$helper$lwd,
        plot_line_styles$trend$lwd,
        plot_line_styles$ols$lwd
    ),
)

dev.off()
message("Saved PNG to ", output_file)
