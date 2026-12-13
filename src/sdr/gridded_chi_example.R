library(latex2exp)

# Residuals of target after a first-order OLS fit on x.
ols_residuals <- function(target, x) {
    as.vector(resid(lm(target ~ x)))
}

generate_gridded_chi_data <- function(n = 100, seed = 42) {
    set.seed(seed)
    x1 <- runif(n, -10, 10)
    x2 <- rnorm(n, mean = 0, sd = 1)
    y <- 0.5 * x1^2 + 0.8 * x2 + rnorm(n, mean = 0, sd = 3)
    data.frame(x1 = x1, x2 = x2, y = y)
}

# Plotting only runs when the file is executed directly, not when sourced.
if (sys.nframe() == 0) {
    data <- generate_gridded_chi_data()
    e12 <- ols_residuals(data$x1, data$x2)
    ey2 <- ols_residuals(data$y, data$x2)

    # Grid cuts span the data range; axes keep R's default padding around it.
    x_lim <- range(e12)
    y_lim <- range(ey2)

    plot_k_grid <- function(u, v, k = NULL, main_title) {
        plot(
            u,
            v,
            type = "n",
            xlab = TeX("$r_{1|2}$"),
            ylab = TeX("$r_{y|2}$"),
            main = main_title,
            font.main = 1
        )
        if (!is.null(k)) {
            abline(
                v = seq(x_lim[1], x_lim[2], length.out = k + 1),
                col = "gray50",
                lty = 2
            )
            abline(
                h = seq(y_lim[1], y_lim[2], length.out = k + 1),
                col = "gray50",
                lty = 2
            )
        }
        points(u, v, pch = 16, col = "gray20")
    }

    image_dir <- "src/sdr/images"
    if (!dir.exists(image_dir)) {
        dir.create(image_dir, recursive = TRUE)
    }
    output_file <- "src/sdr/images/gridded_chi_example.png"

    png(
        filename = output_file,
        width = 1600,
        height = 1600,
        res = 200,
        bg = "white"
    )
    par(
        mfrow = c(2, 2),
        bg = "white",
        mar = c(5, 5, 4, 2),
        pty = "s"
    )
    plot_k_grid(e12, ey2, main_title = TeX("Residuals $r_{y|2}$ vs $r_{1|2}$"))
    plot_k_grid(e12, ey2, k = 2, main_title = TeX("Grid size $2 \\times 2$"))
    plot_k_grid(e12, ey2, k = 5, main_title = TeX("Grid size $5 \\times 5$"))
    plot_k_grid(e12, ey2, k = 10, main_title = TeX("Grid size $10 \\times 10$"))
    dev.off()

    message("Saved PNG to ", output_file)
}
