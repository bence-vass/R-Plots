nice_limits <- function(values, step = 10) {
    c(
        floor(min(values) / step) * step - step,
        ceiling(max(values) / step) * step + step
    )
}

draw_plane <- function(plot_3d, predictor_limits, response_limits) {
    plane_corners <- data.frame(
        x = c(
            predictor_limits[1],
            predictor_limits[2],
            predictor_limits[2],
            predictor_limits[1]
        ),
        y = c(
            predictor_limits[1],
            predictor_limits[2],
            predictor_limits[2],
            predictor_limits[1]
        ),
        z = c(
            response_limits[1],
            response_limits[1],
            response_limits[2],
            response_limits[2]
        )
    )
    plane <- plot_3d$xyz.convert(
        plane_corners$x,
        plane_corners$y,
        plane_corners$z
    )
    polygon(
        plane$x,
        plane$y,
        col = adjustcolor(plot_colors$response_line, alpha.f = 0.25),
        border = plot_colors$response_line,
        lwd = 1.5
    )
    TeX("Plane: $x_1 = x_2$")
}

draw_cube <- function(plot_3d, predictor_limits, response_limits) {
    cube_side <- min(diff(predictor_limits), diff(response_limits))
    cube_centers <- c(
        mean(predictor_limits),
        mean(predictor_limits),
        mean(response_limits)
    )
    half_side <- cube_side / 2
    cube_unit_vertices <- rbind(
        c(-1, -1, -1),
        c(1, -1, -1),
        c(1, 1, -1),
        c(-1, 1, -1),
        c(-1, -1, 1),
        c(1, -1, 1),
        c(1, 1, 1),
        c(-1, 1, 1)
    )
    cube_vertices <- sweep(
        cube_unit_vertices * half_side,
        2,
        cube_centers,
        "+"
    )
    cube_projection <- plot_3d$xyz.convert(cube_vertices)
    silhouette <- chull(cube_projection$x, cube_projection$y)
    polygon(
        cube_projection$x[silhouette],
        cube_projection$y[silhouette],
        col = adjustcolor(plot_colors$response_line, alpha.f = 0.25),
        border = NA
    )
    cube_edges <- rbind(
        c(1, 2),
        c(2, 3),
        c(3, 4),
        c(4, 1),
        c(5, 6),
        c(6, 7),
        c(7, 8),
        c(8, 5),
        c(1, 5),
        c(2, 6),
        c(3, 7),
        c(4, 8)
    )
    segments(
        cube_projection$x[cube_edges[, 1]],
        cube_projection$y[cube_edges[, 1]],
        cube_projection$x[cube_edges[, 2]],
        cube_projection$y[cube_edges[, 2]],
        col = plot_colors$response_line,
        lwd = 1.5
    )
    "Inset cube"
}
