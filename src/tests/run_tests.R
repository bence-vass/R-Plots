# Runs every test under src/tests. Usage (from anywhere): Rscript src/tests/run_tests.R
library(testthat)

args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grep("^--file=", args)])
# Rscript sets --file; source() exposes the path as ofile of the first frame
sourced_path <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
script_path <- if (!is.null(sourced_path)) {
    sourced_path
} else if (length(script_arg) == 1) {
    script_arg
} else {
    NULL
}
tests_dir <- if (!is.null(script_path)) {
    dirname(normalizePath(script_path))
} else {
    file.path(getwd(), "src", "tests")
}

test_files <- list.files(
    tests_dir,
    pattern = "^test_.*\\.[rR]$",
    recursive = TRUE,
    full.names = TRUE
)
if (length(test_files) == 0) {
    stop("No test files found under ", tests_dir)
}

# test_dir() is not recursive, so run it once per folder that holds tests
results <- do.call(
    rbind,
    lapply(unique(dirname(test_files)), function(dir) {
        as.data.frame(test_dir(
            dir,
            reporter = "summary",
            stop_on_failure = FALSE
        ))
    })
)

df <- results
if (any(df$failed > 0 | df$error) && !interactive()) {
    quit(status = 1)
}
