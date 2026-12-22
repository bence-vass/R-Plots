#' Outlying values for every cell: column j is drawn from
#' N(mean_j + shift * sd_j, (sigma * sd_j)^2), with mean_j and sd_j from the clean data.
draw_outlier_values <- function(data, shift, sigma) {
    n <- nrow(data)
    centers <- matrix(colMeans(data), nrow = n, ncol = ncol(data), byrow = TRUE)
    scales <- matrix(
        apply(data, 2, sd),
        nrow = n,
        ncol = ncol(data),
        byrow = TRUE
    )
    centers +
        shift * scales +
        sigma * scales * matrix(rnorm(n * ncol(data)), nrow = n)
}

#' Cellwise contamination (Alqallaf et al., 2009, "Propagation of outliers in
#' multivariate data", Annals of Statistics).
#'
#' Every cell is contaminated independently: X_tilde = (1 - B) * X + B * Z, with
#' B ~ Bernoulli(epsilon) drawn per cell and Z ~ N(mean_j + shift * sd_j, (sigma * sd_j)^2),
#' where mean_j and sd_j are the mean and standard deviation of column j of the clean data.
#' `shift` and `sigma` are therefore in units of standard deviations of the column, so the
#' outliers are equally far away whatever the scale of the data. Because cells
#' are hit independently, a row can contain several, one or no outlying cells, and
#' the expected share of rows with at least one outlier is 1 - (1 - epsilon)^p.
#'
#' @param data Numeric matrix or data frame (the original, clean data).
#' @param epsilon Probability that any single cell is contaminated.
#' @param shift Distance of the outlier mean from the column mean, in column standard deviations.
#' @param sigma Standard deviation of the outliers, in column standard deviations.
#' @param columns Indices of the columns that may be contaminated (default: all).
#' @return List with `original`, `corrupted`, `corrupted_idx` (column-major linear
#'   indices of the contaminated cells), `corrupted_cells` (logical matrix, TRUE =
#'   contaminated cell) and `corrupted_rows` (rows with at least one contaminated cell).
introduce_outliers <- function(
    data,
    epsilon = 0.05,
    shift = 3,
    sigma = 0.5,
    columns = seq_len(ncol(data))
) {
    original <- data
    n <- nrow(original)
    p <- ncol(original)

    # B: independent Bernoulli(epsilon) contamination indicator for every cell
    corrupted_cells <- matrix(FALSE, nrow = n, ncol = p)
    corrupted_cells[, columns] <- runif(n * length(columns)) < epsilon

    # Z: outlying values; they replace the original value where B is TRUE
    Z <- draw_outlier_values(original, shift, sigma)

    corrupted <- original
    corrupted[corrupted_cells] <- Z[corrupted_cells]

    list(
        original = original,
        corrupted = corrupted,
        corrupted_idx = which(corrupted_cells),
        corrupted_cells = corrupted_cells,
        corrupted_rows = which(rowSums(corrupted_cells) > 0)
    )
}

#' Casewise (rowwise) contamination: whole rows are replaced by outliers.
#'
#' A row is contaminated with probability `row_prob`; all its cells in `columns`
#' are then drawn from the same outlier distribution as in [introduce_outliers()]
#' (`shift` and `sigma` in column standard deviations). Choosing
#' `row_prob = 1 - (1 - epsilon)^p` gives the same expected share of affected rows
#' as cellwise contamination with probability epsilon.
#'
#' @inheritParams introduce_outliers
#' @param row_prob Probability that a row is contaminated.
#' @return Same structure as [introduce_outliers()].
introduce_casewise_outliers <- function(
    data,
    row_prob = 0.1,
    shift = 3,
    sigma = 0.5,
    columns = seq_len(ncol(data))
) {
    original <- data
    n <- nrow(original)
    p <- ncol(original)

    bad_rows <- runif(n) < row_prob
    corrupted_cells <- matrix(FALSE, nrow = n, ncol = p)
    corrupted_cells[bad_rows, columns] <- TRUE

    Z <- draw_outlier_values(original, shift, sigma)
    corrupted <- original
    corrupted[corrupted_cells] <- Z[corrupted_cells]

    list(
        original = original,
        corrupted = corrupted,
        corrupted_idx = which(corrupted_cells),
        corrupted_cells = corrupted_cells,
        corrupted_rows = which(bad_rows)
    )
}

#' Generate random data with named columns and apply cellwise contamination.
#'
#' @param n Number of observations.
#' @param p Number of predictors (named x1..xp).
#' @param epsilon Probability that any single cell is contaminated.
#' @param shift Mean of the outlier distribution.
#' @param sigma Standard deviation of the outlier distribution.
#' @param seed Optional random seed.
#' @return See [introduce_outliers()]; `original` and `corrupted` are data frames.
generate_corrupted_data <- function(
    n = 200,
    p = 5,
    epsilon = 0.05,
    shift = 3,
    sigma = 0.5,
    seed = NULL
) {
    if (!is.null(seed)) {
        set.seed(seed)
    }

    original <- as.data.frame(matrix(rnorm(n * p), nrow = n, ncol = p))
    colnames(original) <- paste0("x", seq_len(p))

    introduce_outliers(original, epsilon, shift, sigma)
}

if (sys.nframe() == 0) {
    res <- generate_corrupted_data(seed = 1)
    print(res$corrupted_idx)
}
