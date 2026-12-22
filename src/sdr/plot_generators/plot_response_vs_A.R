plot_response_vs_A <- function(points_data, g, plot_limits) {
    plot(
        points_data$A,
        points_data$y,
        xlim = plot_limits$A,
        ylim = plot_limits$response,
        type = "n",
        xlab = TeX("$A = (x_1 + x_2) / \\sqrt{2}$"),
        ylab = TeX("$y$ (reading ability score)"),
        main = "Response vs. A"
    )
    grid(col = plot_colors$grid)
    a_curve <- seq(plot_limits$A[1], plot_limits$A[2], length.out = 100)
    lines(
        a_curve,
        g(sqrt(2) * a_curve),
        col = plot_line_styles$ols$colour,
        lwd = plot_line_styles$ols$lwd
    )
    points(
        points_data$A,
        points_data$y,
        pch = plot_point_styles$inlier$shape,
        col = plot_point_styles$inlier$colour
    )
}
