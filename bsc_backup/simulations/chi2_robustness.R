
source(this.path::here(..=1, "methods", "perturbation.R"))
source(this.path::here(..=1, "methods", "gridded_chi_squared.R"))
source(this.path::here(..=1, "methods", "utils.R"))


#' Generate synthetic data for the Chi-squared robustness simulation.
#'
#' @param relation Character string describing the underlying relationship between the predictors and the response.
#' @param n Integer sample size for the generated data set.
#' @return A data.frame containing the simulated variables x1, x2, and y.
#'
#' ==========================================================================================================
generate_data <- function(relation = "linear", n = 200) {
  x2 <- runif(n, -3, 3)
  
  if (relation %in% c("linear", "lin")) {
    x1 <- runif(n, -3, 3)
    y  <- 2 * x1 + 1.5 * x2 + rnorm(n, sd = 1)
    
  } else if (relation == "quadratic") {
    x1 <- runif(n, -3, 3)
    y  <- 2 * (x1^2) + 1.5 * x2 + rnorm(n, sd = 1)
    
  } else if (relation == "cubic") {
    x1 <- runif(n, -2, 2)
    y  <- 0.8 * (x1^3) + 1.5 * x2 + rnorm(n, sd = 1)
    
  } else if (relation == "logarithmic") {
    x1 <- runif(n, 0.5, 10)
    y  <- 3 * log(x1) + 1.5 * x2 + rnorm(n, sd = 0.5)
    
  } else if (relation == "exponential") {
    x1 <- runif(n, 0, 3)
    y  <- exp(1.2 * x1) + 1.5 * x2 + rnorm(n, sd = 2)
    
  } else if (relation == "interaction") {
    x1 <- runif(n, -2, 2)
    y  <- 2 * (x1 * x2) + 1.5 * x2 + rnorm(n, sd = 0.5)
    
  } else if (relation == "independent") {
    x1 <- runif(n, -3, 3)
    y  <- 1.5 * x2 + rnorm(n, sd = 1)
    
  } else {
    stop("Unknown relation type. Choose from: 'linear', 'quadratic', 'cubic', 'logarithmic', 'exponential', 'interaction', or 'independent'.")
  }
  
  return(data.frame(x1 = x1, x2 = x2, y = y))
}

#' Run a Monte Carlo-style robustness simulation for the gridded Chi-squared test.
#'
#' @param true_relation Character string indicating the data-generating relationship to test.
#' @param repetitions Integer number of simulation repetitions to run.
#' @param sample_size Integer sample size used in each generated data set.
#' @param outlier_fraction Numeric fraction of observations to corrupt with outliers.
#' @param outlier_strength Numeric magnitude of the outlier perturbation.
#' @param grid_k Integer maximum number of bins passed to gridded_chi_squared.
#' @param p_threshold Numeric significance threshold used to classify a result as detected.
#' @return A list containing the simulation settings, accuracy rates for clean and corrupted data, and detailed per-iteration results.
#'
#' ==========================================================================================================
run_chi2_simulation <- function(
    true_relation = "linear",
    repetitions = 100,
    sample_size = 200,
    outlier_fraction = 0.05,
    outlier_strength = 10.0,
    grid_k = 10,
    p_threshold = 0.05
) {
  
  # Determine expected ground truth (TRUE = non-zero dependence exists between x1 & y|x2)
  is_dependent <- (true_relation != "independent")
  
  results_df <- data.frame(
    iteration       = integer(repetitions),
    stat_clean      = numeric(repetitions),
    stat_corrupted  = numeric(repetitions),
    correct_clean   = logical(repetitions),
    correct_corr    = logical(repetitions)
  )
  
  for (i in seq_len(repetitions)) {
    # 1. Generate fresh data on each iteration
    df_clean <- generate_data(relation = true_relation, n = sample_size)
    
    # 2. Corrupt data with outliers
    out_res <- add_outliers(as.matrix(df_clean), fraction = outlier_fraction, strength = outlier_strength)
    df_corr <- as.data.frame(out_res$X_noisy)
    
    # 3. Clean residuals
    r_x1_x2_clean <- get_ols_res(df_clean$x1, data.frame(x2 = df_clean$x2))
    r_y_x2_clean  <- get_ols_res(df_clean$y,  data.frame(x2 = df_clean$x2))
    res_clean     <- gridded_chi_squared(u = r_x1_x2_clean, v = r_y_x2_clean, K = grid_k, verbose = FALSE)
    
    # 4. Corrupted residuals
    r_x1_x2_corr <- get_ols_res(df_corr$x1, data.frame(x2 = df_corr$x2))
    r_y_x2_corr  <- get_ols_res(df_corr$y,  data.frame(x2 = df_corr$x2))
    res_corr     <- gridded_chi_squared(u = r_x1_x2_corr, v = r_y_x2_corr, K = grid_k, verbose = FALSE)
    
    # 5. Evaluate Decision Accuracy
    detected_clean <- (res_clean < p_threshold)
    detected_corr  <- (res_corr < p_threshold)
    
    results_df$iteration[i]      <- i
    results_df$stat_clean[i]     <- res_clean
    results_df$stat_corrupted[i] <- res_corr
    results_df$correct_clean[i]  <- (detected_clean == is_dependent)
    results_df$correct_corr[i]   <- (detected_corr == is_dependent)
  }
  
  # Summary accuracy percentage
  accuracy_clean <- mean(results_df$correct_clean) * 100
  accuracy_corr  <- mean(results_df$correct_corr) * 100
  
  return(list(
    relation        = true_relation,
    repetitions     = repetitions,
    accuracy_clean  = accuracy_clean,
    accuracy_corr   = accuracy_corr,
    details         = results_df
  ))
}