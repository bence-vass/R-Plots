plot_response_vs_A_orthogonal <- function(points_data, plot_limits) {
    plot(
        points_data$A_orthogonal,
        points_data$y,
        xlim = plot_limits$A_orthogonal,
        ylim = plot_limits$response,
        type = "n",
        xlab = TeX("$A_{\\perp} = (x_2 - x_1) / \\sqrt{2}$"),
        ylab = TeX("$y$ (reading ability score)"),
        main = "Response vs. orthogonal direction"
    )
    grid(col = plot_colors$grid)
    abline(
        h = mean(points_data$y),
        col = plot_line_styles$helper$colour,
        lty = 2,
        lwd = plot_line_styles$helper$lwd
    )
    points(
        points_data$A_orthogonal,
        points_data$y,
        pch = plot_point_styles$inlier$shape,
        col = plot_point_styles$inlier$colour
    )
}
