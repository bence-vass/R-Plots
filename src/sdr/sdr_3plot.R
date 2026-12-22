library(latex2exp)
source("src/theme.R")
source("src/sdr/utils.R")
source("src/sdr/data_gen.R")
source("src/sdr/plot_generators/plot_predictor_plane.R")
source("src/sdr/plot_generators/plot_response_vs_A.R")
source("src/sdr/plot_generators/plot_response_vs_A_orthogonal.R")

points_data <- generate_sdr_data(sample_size = 30)
points_data$A <- (points_data$x1 + points_data$x2) / sqrt(2)
points_data$A_orthogonal <- (points_data$x2 - points_data$x1) / sqrt(2)

# The response plot helper uses this function to draw its reference curve.
g <- function(index_cm) {
    centered_index_cm <- index_cm - 340
    65 + 0.25 * centered_index_cm + 0.002 * centered_index_cm^2
}

predictor_limits <- nice_limits(c(points_data$x1, points_data$x2))
a_limits <- nice_limits(points_data$A)
a_orthogonal_extent <- max(
    5,
    ceiling(max(abs(points_data$A_orthogonal)) / 5) * 5
)
a_orthogonal_limits <- c(-a_orthogonal_extent, a_orthogonal_extent)
a_curve <- seq(a_limits[1], a_limits[2], length.out = 100)
response_limits <- nice_limits(c(
    points_data$y,
    g(
        2 * seq(predictor_limits[1], predictor_limits[2], length.out = 100)
    ),
    g(sqrt(2) * a_curve)
))
plot_limits <- list(
    predictor = predictor_limits,
    response = response_limits,
    A = a_limits,
    A_orthogonal = a_orthogonal_limits
)

image_dir <- "src/out"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/out/sdr_3plot.png"

png(
    filename = output_file,
    width = 5400,
    height = 1800,
    res = 300,
    bg = "white"
)
par(
    mfrow = c(1, 3),
    bg = "white",
    mar = c(6.5, 5, 4, 1.5),
    mgp = c(2.8, 0.9, 0),
    cex = 1.05,
    las = 1
)
plot_predictor_plane(points_data, plot_limits)
plot_response_vs_A(points_data, g, plot_limits)
plot_response_vs_A_orthogonal(points_data, plot_limits)
dev.off()

message("Saved PNG to ", output_file)
