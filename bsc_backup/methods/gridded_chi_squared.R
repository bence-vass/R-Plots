source(this.path::here(..=1, "methods", "utils.R"))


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
#' @return The 25th percentile (lower quartile) of computed p-values across grid sizes.
#'
#' ==========================================================================================================
gridded_chi_squared <- function(
    u, v, K = 10,
    acceptSparseFlag = TRUE,
    earlyEscapeFlag = TRUE,
    plotFlag = FALSE,
    verbose = TRUE,
    simulate = TRUE
) {
  
  # 1. Input Validation
  if (K < 2) {
    stop("K must be at least 2!")
  }
  
  p_vals <- c()
  warnings <- c()
  
  # 2. Iterate across grid dimensions 2 to K
  for (k in 2:K) {
    
    # Construct contingency table
    table <- create_contingency_table(u, v, k, plotFLAG = plotFlag, printTableFlag = FALSE)
    
    # Remove sparse zero-sum rows and columns if flagged
    if (acceptSparseFlag) {
      table <- remove_sparse_rows_cols(table)
    }
    
    # Skip invalid table dimensions (< 2x2 matrix)
    if (nrow(table) < 2 || ncol(table) < 2) {
      if (verbose) {
        cat(sprintf("Skipping k = %d: Dimension smaller than 2x2.\n", k))
      }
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
        
        # Keep the RNG stream deterministic for this evaluation, but do not reset the
        # same seed on every warning-triggered Monte Carlo run within the same call.
        return(suppressWarnings(chisq.test(table, simulate.p.value = simulate)))
      }
    )
    
    new_p_val <- test$p.value
    p_vals <- c(p_vals, new_p_val)
    warnings <- c(warnings, warning_triggered)
    
    # 4. Early escape condition
    if (earlyEscapeFlag && is.na(new_p_val)) {
      if (verbose) {
        cat("Early exit: P-value is NaN\n")
      }
      break
    }
  }
  
  # Handle case where no valid tests were executed
  if (length(p_vals) == 0) {
    if (verbose) cat("No valid chi-squared tests could be executed.\n")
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
      cat(sprintf("  k = %d: %.5f%s\n", i + 1, p_vals[i], suffix))
    }
    cat("\n")
  }
  
  return(lower_q)
}