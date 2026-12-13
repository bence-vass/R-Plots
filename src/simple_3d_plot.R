source("src/3d_scatter_plot.R")

set.seed(42)
sample_size <- 100
plot_data <- data.frame(
    x = rnorm(sample_size),
    y = rnorm(sample_size)
)
plot_data$z <- 0.6 *
    plot_data$x +
    0.4 * plot_data$y +
    rnorm(sample_size, sd = 0.5)

image_dir <- "src/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/images/simple_3d_plot.png"

grDevices::png(
    filename = output_file,
    width = 1800,
    height = 1800,
    res = 300,
    bg = "white"
)
tryCatch(
    {
        plot_3d <- create_3d_scatter_plot(
            x = plot_data$x,
            y = plot_data$y,
            z = plot_data$z,
            xlim = range(plot_data$x),
            ylim = range(plot_data$y),
            zlim = range(plot_data$z),
            xlab = expression(x[1]),
            ylab = expression(x[2]),
            zlab = expression(y),
            main = "Simulated three-dimensional data"
        )
        plot_3d$points3d(
            plot_data$x,
            plot_data$y,
            plot_data$z,
            pch = 16,
            col = "#1F77B4",
            cex = 0.9
        )
    },
    finally = grDevices::dev.off()
)

message("Saved PNG to ", output_file)
