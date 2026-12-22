#' Cellwise contamination (Alqallaf et al., 2009, "Propagation of outliers in
#' multivariate data", Annals of Statistics).
#'
#' Every cell is contaminated independently: X_tilde = (1 - B) * X + B * Z, with
#' B ~ Bernoulli(epsilon) drawn per cell and Z ~ N(shift, sigma^2). Because cells
#' are hit independently, a row can contain several, one or no outlying cells, and
#' the expected share of rows with at least one outlier is 1 - (1 - epsilon)^p.
#'
#' @param data Numeric matrix or data frame (the original, clean data).
#' @param epsilon Probability that any single cell is contaminated.
#' @param shift Mean of the normal distribution the outlying cells are drawn from.
#' @param sigma Standard deviation of that normal distribution.
#' @param columns Indices of the columns that may be contaminated (default: all).
#' @return List with `original`, `corrupted`, `corrupted_idx` (column-major linear
#'   indices of the contaminated cells), `corrupted_cells` (logical matrix, TRUE =
#'   contaminated cell) and `corrupted_rows` (rows with at least one contaminated cell).
introduce_outliers <- function(
    data,
    epsilon = 0.05,
    shift = 5,
    sigma = 1,
    columns = seq_len(ncol(data))
) {
    original <- data
    n <- nrow(original)
    p <- ncol(original)

    # B: independent Bernoulli(epsilon) contamination indicator for every cell
    corrupted_cells <- matrix(FALSE, nrow = n, ncol = p)
    corrupted_cells[, columns] <- runif(n * length(columns)) < epsilon

    # Z: outlying values; they replace the original value where B is TRUE
    Z <- matrix(rnorm(n * p, mean = shift, sd = sigma), nrow = n, ncol = p)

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
#' are then drawn from N(shift, sigma^2). Choosing
#' `row_prob = 1 - (1 - epsilon)^p` gives the same expected share of affected rows
#' as cellwise contamination with probability epsilon.
#'
#' @inheritParams introduce_outliers
#' @param row_prob Probability that a row is contaminated.
#' @return Same structure as [introduce_outliers()].
introduce_casewise_outliers <- function(
    data,
    row_prob = 0.1,
    shift = 5,
    sigma = 1,
    columns = seq_len(ncol(data))
) {
    original <- data
    n <- nrow(original)
    p <- ncol(original)

    bad_rows <- runif(n) < row_prob
    corrupted_cells <- matrix(FALSE, nrow = n, ncol = p)
    corrupted_cells[bad_rows, columns] <- TRUE

    Z <- matrix(rnorm(n * p, mean = shift, sd = sigma), nrow = n, ncol = p)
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
    shift = 5,
    sigma = 1,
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
