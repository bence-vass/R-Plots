



#' Run a Monte Carlo benchmark for feature selection under clean, corrupted, and imputed data.
#'
#' Evaluates the performance of gridded Chi-Squared feature selection on the Friedman 1 
#' benchmark dataset across three data states: True (Clean), Corrupted (Outliers), 
#' and Imputed (cleaned via DDC).
#'
#' @param repetitions Integer number of simulation repetitions to run.
#' @param sample_size Integer number of observations generated per iteration.
#' @param friedman_sd Numeric standard deviation of noise in the Friedman 1 data generator.
#' @param outlier_fraction Numeric fraction of observations to corrupt with outliers.
#' @param outlier_strength Numeric magnitude of outlier perturbation.
#' @param simulate Logical; whether to use Monte Carlo simulation in gridded Chi-Squared test.
#'
#' @return A list containing:
#'   \item{summary}{Aggregation table showing mean selection accuracy, TPR, FPR by condition.}
#'   \item{details}{Data frame containing per-iteration results tagged by dataset condition.}
#'
#' ==========================================================================================================
run_friedman_feature_selection_simulation <- function(
    repetitions = 10,
    sample_size = 100,
    friedman_sd = 1.0,
    outlier_fraction = 0.05,
    outlier_strength = 5.0,
    simulate = TRUE
) {
  
  # Ground truth for Friedman 1: First 5 variables (x1-x5) are true predictors, last 5 (x6-x10) are noise
  ground_truth <- c(rep(TRUE, 5), rep(FALSE, 5))
  feature_names <- paste0("x", 1:10)
  
  # Container for iteration logs
  results_list <- list()
  
  for (i in seq_len(repetitions)) {
    
    # 1. Generate fresh Friedman 1 Clean Data
    friedman_data <- mlbench.friedman1(n = sample_size, sd = friedman_sd)
    y_true <- as.matrix(friedman_data$y)
    X_true <- as.matrix(friedman_data$x)
    colnames(X_true) <- feature_names
    
    # 2. Corrupt Data with Outliers
    res_corrupted <- add_outliers(X_true, fraction = outlier_fraction, strength = outlier_strength)
    X_corrupted <- as.matrix(res_corrupted$X_noisy)
    colnames(X_corrupted) <- feature_names
    
    # 3. Impute Corrupted Data using DDC
    capture.output(res_imputed <- DDC(X_corrupted))
    X_imputed <- as.matrix(res_imputed$Ximp)
    colnames(X_imputed) <- feature_names
    
    # Helper to evaluate feature selection output for a single dataset state
    eval_selection <- function(X_matrix, condition_tag) {
      
      # Run gridded Chi-Squared feature selection using exact function call
      sel_res <- select_variables_w_gridded_chi(
        y = y_true,
        X = X_matrix,
        simulate = simulate
      )
      
      # Extract boolean vector of selection flags from 1-row matrix `$table`
      selected <- as.logical(sel_res$table[1, ])
      
      # Compute Performance Metrics
      correct <- (selected == ground_truth)
      accuracy <- mean(correct)
      tpr <- sum(selected & ground_truth) / sum(ground_truth)     # True Positive Rate
      fpr <- sum(selected & !ground_truth) / sum(!ground_truth)   # False Positive Rate
      
      data.frame(
        iteration      = i,
        condition      = condition_tag,
        accuracy       = accuracy,
        tpr            = tpr,
        fpr            = fpr,
        selected_count = sum(selected)
      )
    }
    
    # 4. Evaluate across all three conditions for current iteration
    df_true <- eval_selection(X_true, "True")
    df_corr <- eval_selection(X_corrupted, "Corrupted")
    df_imp  <- eval_selection(X_imputed, "Imputed")
    
    results_list[[i]] <- rbind(df_true, df_corr, df_imp)
  }
  
  # Combine detailed results into one data frame
  details_df <- do.call(rbind, results_list)
  
  # Aggregated performance summary (% across repetitions)
  summary_table <- aggregate(
    cbind(accuracy, tpr, fpr) ~ condition, 
    data = details_df, 
    FUN = function(x) round(mean(x) * 100, 2)
  )
  
  return(list(
    summary = summary_table,
    details = details_df
  ))
}