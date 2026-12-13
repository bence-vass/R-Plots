library(latex2exp)

source("src/theme.R")
source("src/sdr/utils.R")
source("src/sdr/data_gen.R")
source("src/3d_scatter_plot.R")

points_data <- generate_sdr_data()

# Keep the same axis ranges in both panels so their geometry is comparable.
predictor_limits <- nice_limits(c(points_data$x1, points_data$x2))
response_limits <- nice_limits(points_data$y)
response_span_difference <- diff(predictor_limits) - diff(response_limits)
if (response_span_difference > 0) {
    response_limits[1] <- response_limits[1] - response_span_difference
}
plot_limits <- list(
    predictor = predictor_limits,
    response = response_limits
)

draw_sdr_scatter_plot <- function(geometry = c("plane", "cube"), main_title) {
    geometry <- match.arg(geometry)
    predictor_limits <- plot_limits$predictor
    response_limits <- plot_limits$response

    plot_3d <- create_3d_scatter_plot(
        x = points_data$x1,
        y = points_data$x2,
        z = points_data$y,
        xlim = predictor_limits,
        ylim = predictor_limits,
        zlim = response_limits,
        xlab = TeX("$\\textbf{x}_1$ \\textbf{(height, cm)}"),
        ylab = TeX("$\\textbf{x}_2$ \\textbf{(arm span, cm)}"),
        zlab = TeX(
            "$\\textbf{y}$ \\textbf{(reading ability score)}"
        ),
        main = main_title
    )

    shape_legend <- if (geometry == "plane") {
        draw_plane(plot_3d, predictor_limits, response_limits)
    } else {
        draw_cube(plot_3d, predictor_limits, response_limits)
    }

    plot_3d$points3d(
        points_data$x1,
        points_data$x2,
        points_data$y,
        pch = 16,
        col = plot_colors$data_points,
        cex = 0.9
    )
    legend(
        "topleft",
        inset = 0.02,
        horiz = FALSE,
        legend = c("Data points", shape_legend),
        col = c(
            plot_colors$data_points,
            adjustcolor(plot_colors$response_line, alpha.f = 0.5)
        ),
        pch = c(16, 15),
        bty = "o",
        bg = "white",
        box.col = "#D3D7DC",
        box.lwd = 0.8,
        cex = 0.8,
        xpd = TRUE
    )

    # Return the projection handle so callers can add layers without auto-printing it.
    invisible(plot_3d)
}

image_dir <- "src/sdr/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/sdr/images/sdr_vs_var_sel.png"

png(
    filename = output_file,
    width = 3600,
    height = 1800,
    res = 300,
    bg = "white"
)
par(
    mfrow = c(1, 2),
    bg = "white",
    mar = c(6, 4, 4, 2),
    oma = c(0, 0, 3, 0),
    mgp = c(2.8, 0.9, 0),
    cex = 1.05,
    las = 1
)
draw_sdr_scatter_plot(
    main_title = "Reading ability: height and arm span"
)
draw_sdr_scatter_plot(
    geometry = "cube",
    main_title = "Reading ability: height and arm span"
)
mtext(
    "Reading ability: predictor plane and reference cube",
    side = 3,
    outer = TRUE,
    line = 1,
    cex = 1.35,
    font = 2
)
dev.off()

message("Saved PNG to ", output_file)
