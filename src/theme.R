plot_colors <- list(
    data_points = "#1F77B4",
    response_line = "#D62728",
    reference_line = "#000000",
    grid = "#D9DDE2",
    outlier = "#D62728"
)

plot_line_styles <- list(
    trend = list(
        colour = plot_colors$reference_line,
        linetype = "solid",
        linewidth = 0.9,
        lwd = 1.8
    ),
    ols = list(
        colour = plot_colors$response_line,
        linetype = "solid",
        linewidth = 1,
        lwd = 2
    ),
    helper = list(
        colour = "#555555",
        linetype = "dashed",
        linewidth = 0.35,
        lwd = 0.9
    ),
    imputation = list(
        colour = plot_colors$outlier,
        linetype = "dashed",
        linewidth = 0.6
    )
)

plot_point_styles <- list(
    inlier = list(colour = plot_colors$data_points, shape = 16),
    outlier = list(colour = plot_colors$outlier, shape = 17),
    observed_outlier = list(
        colour = plot_colors$outlier,
        fill = "white",
        shape = 24,
        stroke = 0.8
    ),
    imputed = list(
        colour = "white",
        fill = plot_colors$outlier,
        shape = 24,
        stroke = 0.6
    )
)

publication_theme <- function() {
    theme_bw(base_size = 11) +
        theme(
            plot.title = element_text(
                face = "bold",
                size = rel(1.35),
                hjust = 0
            ),
            plot.subtitle = element_text(
                size = rel(1.05),
                colour = "#666666",
                hjust = 0
            ),
            axis.title = element_text(
                face = "bold",
                size = rel(1.05)
            ),
            axis.text = element_text(size = rel(0.95)),
            legend.title = element_text(size = rel(1)),
            legend.text = element_text(size = rel(0.95)),
            panel.grid.major = element_line(
                colour = plot_colors$grid,
                linewidth = 0.3
            ),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(
                colour = "black",
                fill = NA,
                linewidth = 0.8
            ),
            axis.ticks = element_line(colour = "black", linewidth = 0.8),
            axis.ticks.length = unit(0.15, "cm")
        )
}

outlier_plot_theme <- function(plot_margin = margin(5.5, 5.5, 5.5, 5.5, "pt")) {
    publication_theme() +
        theme(
            legend.position = c(0, 1),
            legend.justification = c(0, 1),
            legend.background = element_rect(
                fill = "white",
                colour = "black",
                linewidth = 0.5
            ),
            legend.text = element_text(size = rel(0.85)),
            legend.key.width = unit(0.5, "cm"),
            legend.key.height = unit(0.4, "cm"),
            legend.spacing.x = unit(0.12, "cm"),
            legend.spacing.y = unit(0.06, "cm"),
            legend.margin = margin(7, 8, 7, 8, "pt"),
            plot.title = element_text(
                hjust = 0.5,
                margin = margin(b = 16, unit = "pt")
            ),
            plot.margin = plot_margin,
            aspect.ratio = 1
        )
}

outlier_legend <- function(...) {
    graphics::legend(
        "topleft",
        inset = 0,
        bty = "o",
        bg = "white",
        cex = 0.72,
        x.intersp = 0.7,
        y.intersp = 0.7,
        box.lwd = 0.8,
        ...
    )
}
