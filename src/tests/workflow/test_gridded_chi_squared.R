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

repo_root <- find_repo_root()
source(file.path(repo_root, "bsc_backup", "methods", "gridded_chi_squared.R"))

collect_warnings <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(
        expr,
        warning = function(w) {
            msgs <<- c(msgs, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    list(value = value, warnings = msgs)
}

has_warning <- function(res, pattern) any(grepl(pattern, res$warnings))

# Input validation: K < 2 must stop with an error.
test_that("K below 2 is rejected", {
    expect_error(gridded_chi_squared(1:10, 1:10, K = 1), "at least 2")
})

# Two unrelated normal samples: result is a number in [0, 1] and does not reject H0.
test_that("independent data gives a large lower-quartile p-value", {
    set.seed(1)
    u <- rnorm(500)
    v <- rnorm(500)
    res <- collect_warnings(gridded_chi_squared(
        u,
        v,
        verbose = FALSE,
        simulate = FALSE
    ))
    expect_true(is.numeric(res$value))
    expect_gte(res$value, 0)
    expect_lte(res$value, 1)
    expect_gt(res$value, 0.05)
})

# v = u^2 + small noise (nonlinear dependence): the lower quartile must reject H0.
test_that("dependent data gives a small lower-quartile p-value", {
    set.seed(2)
    u <- rnorm(500)
    v <- u^2 + rnorm(500, sd = 0.1)
    res <- collect_warnings(gridded_chi_squared(
        u,
        v,
        verbose = FALSE,
        simulate = FALSE
    ))
    expect_lt(res$value, 0.05)
})

# Large clean sample: no table is skipped, so no skip or "too few p-values" warning appears.
test_that("well-populated tables produce no skip or short-count warnings", {
    set.seed(3)
    u <- rnorm(5000)
    v <- rnorm(5000)
    res <- collect_warnings(
        gridded_chi_squared(u, v, K = 4, verbose = FALSE, simulate = FALSE)
    )
    expect_false(has_warning(res, "only \\d+ of \\d+"))
    expect_false(has_warning(res, "skipped"))
})

# An outlier leaves empty bins; with acceptSparseFlag = TRUE they are dropped and a warning is raised.
test_that("warns when empty rows/columns are removed", {
    set.seed(4)
    u <- c(rnorm(200), 100)
    v <- c(rnorm(200), 100)
    res <- collect_warnings(gridded_chi_squared(
        u,
        v,
        K = 6,
        verbose = FALSE,
        simulate = FALSE
    ))
    expect_true(has_warning(res, "removed \\d+ empty row"))
})

# Same outlier data with acceptSparseFlag = FALSE: nothing is removed, so no removal warning.
test_that("does not warn about sparse removal when the flag is off", {
    set.seed(4)
    u <- c(rnorm(200), 100)
    v <- c(rnorm(200), 100)
    res <- collect_warnings(
        gridded_chi_squared(
            u,
            v,
            K = 6,
            acceptSparseFlag = FALSE,
            earlyEscapeFlag = FALSE,
            verbose = FALSE,
            simulate = FALSE
        )
    )
    expect_false(has_warning(res, "removed \\d+ empty row"))
})

# A single-level factor always gives a table narrower than 2x2: every k is skipped with a warning and the result is NA.
test_that("warns and returns NA when every table is smaller than 2x2", {
    u <- factor(rep("a", 20))
    v <- factor(rep(c("x", "y"), 10))
    res <- collect_warnings(gridded_chi_squared(u, v, K = 3, verbose = FALSE))
    expect_true(is.na(res$value))
    expect_true(has_warning(res, "smaller than 2x2"))
})

# When all tests are skipped, the "only N of K-1 p-values" warning reports 0 of 2 for K = 3.
test_that("warns when fewer than K-1 p-values were computed", {
    u <- factor(rep("a", 20))
    v <- factor(rep(c("x", "y"), 10))
    res <- collect_warnings(gridded_chi_squared(u, v, K = 3, verbose = FALSE))
    expect_true(has_warning(res, "only 0 of 2 expected"))
})

# Empty bins kept (acceptSparseFlag = FALSE) can yield a NaN p-value; earlyEscapeFlag must stop the loop and warn.
test_that("a NaN p-value stops the loop early with a warning", {
    set.seed(6)
    u <- c(rnorm(200), 100)
    v <- c(rnorm(200), 100)
    res <- collect_warnings(
        gridded_chi_squared(
            u,
            v,
            K = 10,
            acceptSparseFlag = FALSE,
            earlyEscapeFlag = TRUE,
            verbose = FALSE,
            simulate = FALSE
        )
    )
    expect_true(has_warning(res, "NaN p-value"))
    expect_true(has_warning(res, "only \\d+ of 9 expected"))
})

# Observations with NA are dropped by the binning, so the user is warned how many.
test_that("warns when inputs contain NA", {
    set.seed(7)
    u <- rnorm(300)
    v <- rnorm(300)
    u[1:3] <- NA
    res <- collect_warnings(gridded_chi_squared(
        u,
        v,
        K = 3,
        verbose = FALSE,
        simulate = FALSE
    ))
    expect_true(has_warning(res, "3 of 300 observation"))
})

# The NaN that ends the loop must not count as a computed p-value, and verbose output must not crash.
test_that("NaN p-value is not counted and verbose mode survives it", {
    set.seed(6)
    u <- c(rnorm(200), 100)
    v <- c(rnorm(200), 100)
    res <- collect_warnings(
        capture.output(
            gridded_chi_squared(
                u,
                v,
                K = 10,
                acceptSparseFlag = FALSE,
                earlyEscapeFlag = TRUE,
                verbose = TRUE,
                simulate = FALSE
            )
        )
    )
    expect_true(has_warning(res, "only 1 of 9 expected"))
})

# Monte Carlo p-values (simulate = TRUE) are identical across runs when the same seed is given.
test_that("same seed gives identical results with simulate = TRUE", {
    set.seed(8)
    u <- rnorm(60)
    v <- rnorm(60)
    run <- function() {
        suppressWarnings(
            gridded_chi_squared(
                u,
                v,
                K = 6,
                verbose = FALSE,
                simulate = TRUE,
                seed = 123
            )
        )
    }
    expect_identical(run(), run())
})

# Warnings are real warning() calls, not verbose-only output.
test_that("warnings are emitted even when verbose is FALSE", {
    u <- factor(rep("a", 20))
    v <- factor(rep(c("x", "y"), 10))
    expect_warning(
        gridded_chi_squared(u, v, K = 2, verbose = FALSE),
        "smaller than 2x2"
    )
})
