plot_predictor_plane <- function(points_data, plot_limits) {
    plot(
        points_data$x1,
        points_data$x2,
        xlim = plot_limits$predictor,
        ylim = plot_limits$predictor,
        type = "n",
        xlab = TeX("$x_1$ (height, cm)"),
        ylab = TeX("$x_2$ (arm span, cm)"),
        main = "Predictor plane",
        asp = 1
    )
    grid(col = plot_colors$grid)
    abline(
        a = 0,
        b = 1,
        col = plot_line_styles$ols$colour,
        lwd = plot_line_styles$ols$lwd
    )
    points(
        points_data$x1,
        points_data$x2,
        pch = plot_point_styles$inlier$shape,
        col = plot_point_styles$inlier$colour
    )
}
