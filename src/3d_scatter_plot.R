library(scatterplot3d)

create_3d_scatter_plot <- function(
    x,
    y,
    z,
    xlim,
    ylim,
    zlim,
    xlab,
    ylab,
    zlab,
    main = NULL,
    angle = 55,
    scale.y = 1,
    ...
) {
    scatterplot3d(
        x = x,
        y = y,
        z = z,
        xlim = xlim,
        ylim = ylim,
        zlim = zlim,
        xaxs = "i",
        yaxs = "i",
        xlab = xlab,
        ylab = ylab,
        zlab = zlab,
        type = "n",
        angle = angle,
        scale.y = scale.y,
        main = main,
        grid = TRUE,
        box = TRUE,
        col.axis = "#333333",
        col.grid = "#D9DDE2",
        col.lab = "#222222",
        col.main = "#222222",
        cex.axis = 0.95,
        cex.lab = 1.05,
        cex.main = 1.25,
        font.main = 2,
        mar = c(5, 4, 4, 2) + 0.1,
        ...
    )
}
