

#' Inject zero-mean Gaussian noise into a numeric vector, matrix, or data frame.
#'
#' @param X Numeric matrix, data frame, or vector.
#' @param sd Standard deviation of Gaussian noise distribution (default = 0.1).
#' @param mean Mean of Gaussian noise distribution (default = 0.0).
#'
#' @return Corrupted data structure with added Gaussian noise.
#' ==========================================================================================================
add_gaussian_noise <- function(X, sd = 0.1, mean = 0.0) {
  
  if (is.matrix(X)) {
    noise <- matrix(rnorm(length(X), mean = mean, sd = sd), nrow = nrow(X), ncol = ncol(X))
  } else if (is.data.frame(X)) {
    noise <- as.data.frame(matrix(rnorm(length(as.matrix(X)), mean = mean, sd = sd), nrow = nrow(X), ncol = ncol(X)))
    colnames(noise) <- colnames(X)
  } else {
    noise <- rnorm(length(X), mean = mean, sd = sd)
  }
  
  return(X + noise)
}



#' Inject Extreme Outliers into a Matrix, Data Frame, or Vector
#'
#' Randomly selects a specified fraction of elements across the dataset and 
#' adds extreme values (perturbations) to simulate data corruption or outliers.
#'
#' @param X Matrix, data frame, or numeric vector.
#' @param fraction Numeric proportion of total cells to corrupt (default = 0.05, i.e., 5%).
#' @param strength Numeric magnitude of the outlier spike (default = 5).
#' @param random_sign Logical; if TRUE, outliers are added or subtracted randomly (default = TRUE).
#'
#' @return A list containing:
#'   \item{X_noisy}{Corrupted dataset with same dimensions/class as input \code{X}.}
#'   \item{outlier_indices}{1D element indices corresponding to corrupted positions.}
#'   \item{n_outliers}{Total count of injected outliers.}
#' ==========================================================================================================
add_outliers <- function(X, fraction = 0.05, strength = 5, random_sign = TRUE) {
  
  # Calculate total cells and target outlier count
  n_cells <- length(as.matrix(X))
  n_outliers <- floor(n_cells * fraction)
  
  # Randomly select flat cell indices for corruption
  outlier_indices <- sample(seq_len(n_cells), n_outliers)
  
  # Duplicate dataset to preserve original input
  X_noisy <- X
  
  # Generate perturbation values (fixed sign or random +/- direction)
  if (random_sign) {
    signs <- sample(c(-1, 1), size = n_outliers, replace = TRUE)
    perturbation <- signs * strength
  } else {
    perturbation <- strength
  }
  
  # Inject outliers while retaining original object structure/matrix dimensions
  X_noisy[outlier_indices] <- X_noisy[outlier_indices] + perturbation
  
  return(list(
    X_noisy = X_noisy, 
    outlier_indices = outlier_indices,
    n_outliers = n_outliers
  ))
}

