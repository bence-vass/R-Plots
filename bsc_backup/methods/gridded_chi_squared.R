source(this.path::here(.. = 1, "methods", "utils.R"))


#' Computes gridded Chi-Squared independence tests across multiple bin dimensions (2 to K).
#'
#' @param u Vector for the column variable.
#' @param v Vector for the row variable.
#' @param K Maximum number of bins (must be at least 2).
#' @param acceptSparseFlag Logical; if TRUE, removes zero-sum rows and columns prior to testing.
#' @param earlyEscapeFlag Logical; if TRUE, terminates early when a p-value evaluates to NaN.
#' @param plotFlag Logical; if TRUE, plots the contingency table at each step.
#' @param verbose Logical; if TRUE, prints diagnostic output and the 25th percentile p-value conclusion.
#' @param simulate Logical; if TRUE, simulates p-values via Monte Carlo test when warnings occur.
#' @param seed Optional integer; if given, calls set.seed(seed) once at the start so the Monte Carlo
#'   p-values are reproducible. This sets the global RNG state.
#' @return The 25th percentile (lower quartile) of computed p-values across grid sizes.
#'
#' ==========================================================================================================
gridded_chi_squared <- function(
    u,
    v,
    K = 10,
    acceptSparseFlag = TRUE,
    earlyEscapeFlag = TRUE,
    plotFlag = FALSE,
    verbose = TRUE,
    simulate = TRUE,
    seed = NULL
) {
    # 1. Input Validation
    if (K < 2) {
        stop("K must be at least 2!")
    }

    if (!is.null(seed)) {
        set.seed(seed)
    }

    # p-value of each executed test, in loop order (NaN included)
    p_vals <- c()
    # grid size k that produced each entry of p_vals (skipped k are absent)
    ks <- c()
    # TRUE where chisq.test warned and the Monte Carlo fallback was used for that p-value
    warnings <- c()

    # Rows with NA in either variable are silently dropped by cut()/table()
    n_na <- sum(is.na(u) | is.na(v))
    if (n_na > 0) {
        warning(
            sprintf(
                "gridded_chi_squared: %d of %d observation(s) contain NA and are excluded from the tables.",
                n_na,
                length(u)
            ),
            call. = FALSE
        )
    }

    # 2. Iterate across grid dimensions 2 to K
    for (k in 2:K) {
        # Construct contingency table
        table <- create_contingency_table(
            u,
            v,
            k,
            plotFLAG = plotFlag,
            printTableFlag = FALSE
        )

        # Remove sparse zero-sum rows and columns if flagged
        if (acceptSparseFlag) {
            full_dim <- dim(table)
            table <- remove_sparse_rows_cols(table)
            if (!identical(as.integer(dim(table)), as.integer(full_dim))) {
                warning(
                    sprintf(
                        "gridded_chi_squared: k = %d: removed %d empty row(s) and %d empty column(s) (%dx%d -> %dx%d).",
                        k,
                        full_dim[1] - nrow(table),
                        full_dim[2] - ncol(table),
                        full_dim[1],
                        full_dim[2],
                        nrow(table),
                        ncol(table)
                    ),
                    call. = FALSE
                )
            }
        }

        # Skip invalid table dimensions (< 2x2 matrix)
        if (nrow(table) < 2 || ncol(table) < 2) {
            warning(
                sprintf(
                    "gridded_chi_squared: k = %d skipped: table is %dx%d, smaller than 2x2.",
                    k,
                    nrow(table),
                    ncol(table)
                ),
                call. = FALSE
            )
            next
        }

        warning_triggered <- FALSE

        # 3. Perform Chi-Squared test with fallback handling
        test <- tryCatch(
            {
                chisq.test(table, simulate.p.value = FALSE)
            },
            warning = function(w) {
                warning_triggered <<- TRUE

                # Monte Carlo draws come from the global RNG; pass `seed` for reproducible results.
                return(suppressWarnings(chisq.test(
                    table,
                    simulate.p.value = simulate
                )))
            }
        )

        new_p_val <- test$p.value
        p_vals <- c(p_vals, new_p_val)
        ks <- c(ks, k)
        warnings <- c(warnings, warning_triggered)

        # 4. Early escape condition
        if (earlyEscapeFlag && is.na(new_p_val)) {
            # NaN arises when chisq.test divides by a zero expected count (an empty row/column
            # kept because acceptSparseFlag = FALSE) or when the input has non-finite values.
            warning(
                sprintf(
                    "gridded_chi_squared: k = %d returned a NaN p-value; stopping early, k = %d..%d not tested.",
                    k,
                    k + 1,
                    K
                ),
                call. = FALSE
            )
            break
        }
    }

    # NaN p-values are dropped by the quartile, so only valid ones count as computed
    n_valid <- sum(!is.na(p_vals))
    expected_n <- K - 1
    if (n_valid < expected_n) {
        warning(
            sprintf(
                "gridded_chi_squared: only %d of %d expected p-values computed; the lower quartile uses fewer tests than the paper.",
                n_valid,
                expected_n
            ),
            call. = FALSE
        )
    }

    # Handle case where no valid tests were executed
    if (n_valid == 0) {
        if (verbose) {
            cat("No valid chi-squared tests could be executed.\n")
        }
        return(NA)
    }

    # 5. Summary statistics and output
    lower_q <- quantile(p_vals, 0.25, na.rm = TRUE)

    if (verbose) {
        if (lower_q < 0.05) {
            cat("Reject H0: Variables are related.\n")
        } else {
            cat("Accept H0: Variables are NOT related.\n")
        }

        cat("P-Values:\n")
        for (i in seq_along(p_vals)) {
            suffix <- if (warnings[i]) " (!)" else ""
            cat(sprintf("  k = %d: %.5f%s\n", ks[i], p_vals[i], suffix))
        }
        cat("\n")
    }

    return(lower_q)
}
