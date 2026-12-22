library(testthat)

find_repo_root <- function(start = getwd()) {
    dir <- normalizePath(start)
    while (
        !file.exists(file.path(
            dir,
            "bsc_backup",
            "methods",
            "gridded_chi_squared.R"
        ))
    ) {
        parent <- dirname(dir)
        if (parent == dir) {
            stop("Repository root not found")
        }
        dir <- parent
    }
    dir
}

# gridded_chi_select.R sources its dependency relative to the repo root
repo_root <- find_repo_root()
old_wd <- setwd(repo_root)
source(file.path(repo_root, "src", "workflow", "gridded_chi_select.R"))
setwd(old_wd)

# Named columns keep their names; unnamed ones get V1, V2, ...
test_that("column_labels uses names or falls back to V1..Vn", {
    named <- matrix(1:6, ncol = 2, dimnames = list(NULL, c("a", "b")))
    unnamed <- matrix(1:6, ncol = 2)
    expect_equal(column_labels(named), c("a", "b"))
    expect_equal(column_labels(unnamed), c("V1", "V2"))
})

# With zero predictor columns the residual is just the mean-centred variable.
test_that("ols_residuals centres v when there are no predictors", {
    v <- c(1, 2, 3, 4)
    res <- ols_residuals(v, matrix(numeric(0), nrow = 4, ncol = 0))
    expect_equal(res, v - mean(v))
})

# v is an exact linear function of x, so the OLS residuals are ~0.
test_that("ols_residuals removes the linear effect of the predictor", {
    set.seed(1)
    x <- rnorm(100)
    v <- 2 * x + 1
    res <- ols_residuals(v, matrix(x, ncol = 1, dimnames = list(NULL, "x")))
    expect_lt(max(abs(res)), 1e-8)
})

# All predictors significant: nothing is eliminated (NULL).
test_that("pick_least_significant returns NULL when all p-values are below alpha", {
    expect_null(pick_least_significant(c("1" = 0.01, "2" = 0.03)))
})

# The predictor with the largest p-value is chosen; the result is its column index (name), not its position.
test_that("pick_least_significant returns the index with the largest p-value", {
    p <- c("1" = 0.01, "3" = 0.40, "5" = 0.20)
    expect_equal(pick_least_significant(p), 3L)
})

# NA p-values (untestable predictors) are never removed; if all are NA, nothing is eliminated.
test_that("pick_least_significant ignores NA and returns NULL when all are NA", {
    expect_equal(pick_least_significant(c("1" = NA, "2" = 0.5)), 2L)
    expect_null(pick_least_significant(c("1" = NA_real_, "2" = NA_real_)))
})

# The full selection with Monte Carlo p-values is reproducible when a seed is given.
test_that("select_variables_w_gridded_chi is reproducible with a seed", {
    set.seed(9)
    n <- 80
    X <- cbind(a = rnorm(n), b = rnorm(n))
    y <- X[, "a"] + rnorm(n, sd = 0.5)
    run <- function() {
        suppressWarnings(
            select_variables_w_gridded_chi(
                y,
                X,
                simulate = TRUE,
                seed = 7
            )$table
        )
    }
    expect_identical(run(), run())
})

# End to end: y depends nonlinearly on "signal" only, so "signal" is kept and "noise" is dropped.
test_that("backward elimination keeps the relevant predictor and drops noise", {
    set.seed(42)
    n <- 600
    X <- cbind(signal = rnorm(n), noise = rnorm(n))
    y <- X[, "signal"]^2 + X[, "signal"] + rnorm(n, sd = 0.1)

    out <- suppressWarnings(
        select_variables_w_gridded_chi(y, X, simulate = FALSE)
    )

    expect_equal(out$mode, "gridded_chi_squared")
    expect_equal(colnames(out$table), c("signal", "noise"))
    expect_true(out$table[1, "signal"])
    expect_false(out$table[1, "noise"])
})
