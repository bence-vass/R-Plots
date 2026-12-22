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

# gridded_chi_squared.R sources methods/utils.R
source(file.path(
    find_repo_root(),
    "bsc_backup",
    "methods",
    "gridded_chi_squared.R"
))

# Infinite input must fail with a clear message instead of an obscure seq()/cut() error.
test_that("bin_variable rejects infinite values", {
    expect_error(bin_variable(c(1, 2, Inf), "u", k = 2), "infinite")
})

# Input with no usable values must fail clearly.
test_that("bin_variable rejects all-NA input", {
    expect_error(
        bin_variable(c(NA_real_, NA_real_), "u", k = 2),
        "no finite values"
    )
})

# A predictor literally named "target" must not be mistaken for the response.
test_that("get_ols_res works when a predictor is named target", {
    set.seed(1)
    x <- rnorm(100)
    y <- 3 * x + 1
    res <- get_ols_res(y, data.frame(target = x))
    expect_lt(max(abs(res)), 1e-8)
})

# Same result whatever the predictor is called.
test_that("get_ols_res residuals do not depend on predictor names", {
    set.seed(2)
    x <- rnorm(100)
    y <- x + rnorm(100)
    expect_equal(
        unname(get_ols_res(y, data.frame(target = x))),
        unname(get_ols_res(y, data.frame(z = x)))
    )
})

# Polynomial branch still fits: y = x^2 is captured exactly by an order-2 fit.
test_that("get_ols_res supports polynomial order", {
    set.seed(3)
    x <- rnorm(100)
    y <- x^2
    res <- get_ols_res(y, data.frame(x = x), ols_order = 2)
    expect_lt(max(abs(res)), 1e-8)
})
