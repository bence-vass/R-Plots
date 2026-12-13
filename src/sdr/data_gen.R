generate_sdr_data <- function(sample_size = 100, sigma = 4, seed = 42) {
    # Reset the random seed so the same inputs produce the same sample.
    set.seed(seed)

    # x1 = round(U), U ~ Uniform(150, 190).
    # x2 = x1 + eta, with 140 <= x2 <= 200.
    # eta ~ Normal(0, 5^2).
    height_cm <- round(runif(sample_size, min = 150, max = 190))
    arm_span_cm <- pmin(
        200,
        pmax(140, round(height_cm + rnorm(sample_size, mean = 0, sd = 5)))
    )

    # Store the two predictors in the returned data frame.
    points_data <- data.frame(
        x1 = height_cm,
        x2 = arm_span_cm
    )

    # z = x1 + x2; center z at 340 cm before computing the response.
    combined_index_cm <- points_data$x1 + points_data$x2
    centered_index_cm <- combined_index_cm - 340

    # y = 65 + 0.25(z - 340) + 0.002(z - 340)^2 + epsilon,
    # where epsilon ~ Normal(0, sigma^2).
    points_data$y <- 65 +
        0.25 * centered_index_cm +
        0.002 * centered_index_cm^2 +
        rnorm(sample_size, mean = 0, sd = sigma)

    # x3 ~ Poisson(8), an independent count-valued predictor.
    points_data$x3 <- rpois(sample_size, lambda = 8)

    # Return one row per simulated observation.
    points_data
}
