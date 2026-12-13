library(cellWise)

#' Run DDC, Impute Corrupted Data, and Evaluate Cell-Wise Detection Metrics
#'
#' @param X Numeric matrix or data frame containing noisy data.
#' @param outlier_indices Optional integer vector of flat 1D element indices for true outliers.
#' @param alpha Quantile probability for the chi-square threshold cutoff (default = 0.99).
#'
#' @return A list containing:
#'   \item{X_imputed}{The imputed matrix returned by DDC.}
#'   \item{detected_mask}{Logical matrix of detected outlier positions.}
#'   \item{detected_indices}{1D element indices of detected outliers.}
#'   \item{metrics}{(If outlier_indices given) List of TP, FP, FN, TN, Recall/TPR, Precision, FPR, and F1-Score.}
#' ==========================================================================================================
evaluate_ddc <- function(X, outlier_indices = NULL, alpha = 0.99) {
  
  # 1. Run DDC analysis
  ddc_res <- DDC(X)
  
  # 2. Extract Imputed Matrix
  # DDC returns $remp (reconstructed/imputed dataset)
  X_imputed <- ddc_res$remp 
  
  # 3. Create 2D Boolean Mask for Detected Outliers
  detected_mask <- matrix(FALSE, nrow = nrow(X), ncol = ncol(X))
  cutoff <- sqrt(qchisq(alpha, df = 1))
  
  if (!is.null(ddc_res$stdResid)) {
    detected_mask[, ddc_res$colInAnalysis] <- abs(ddc_res$stdResid) > cutoff
  }
  
  detected_indices <- which(detected_mask)
  
  # 4. Prepare return list
  out <- list(
    X_imputed = X_imputed,
    detected_mask = detected_mask,
    detected_indices = detected_indices,
    metrics = NULL
  )
  
  # 5. Compute Metrics ONLY IF true outlier indices are provided
  if (!is.null(outlier_indices)) {
    
    # Create 2D Boolean Mask for True Injected Outliers
    true_mask <- matrix(FALSE, nrow = nrow(X), ncol = ncol(X))
    true_mask[outlier_indices] <- TRUE
    
    # Calculate Truth Table Counts
    TP <- sum(true_mask & detected_mask)   # Correctly caught outliers
    FP <- sum(!true_mask & detected_mask)  # Clean cells falsely accused
    FN <- sum(true_mask & !detected_mask)  # Missed true outliers
    TN <- sum(!true_mask & !detected_mask) # Clean cells correctly kept
    
    # Compute Classification Metrics
    TPR <- ifelse((TP + FN) > 0, TP / (TP + FN), 0)  # Recall / Sensitivity
    Precision <- ifelse((TP + FP) > 0, TP / (TP + FP), 0)
    FPR <- ifelse((FP + TN) > 0, FP / (FP + TN), 0)
    F1 <- ifelse((Precision + TPR) > 0, 2 * (Precision * TPR) / (Precision + TPR), 0)
    
    # Truth Table Matrix
    truth_table <- matrix(
      c(TN, FP, FN, TP),
      nrow = 2,
      byrow = TRUE,
      dimnames = list(Actual = c("Clean", "Outlier"),
                      Predicted = c("Clean", "Outlier"))
    )
    
    out$metrics <- list(
      truth_table = truth_table,
      TP = TP,
      FP = FP,
      FN = FN,
      TN = TN,
      TPR_pct = TPR * 100,       # Recall (%)
      Precision_pct = Precision * 100, # Precision (%)
      FPR_pct = FPR * 100,       # False Positive Rate (%)
      F1_score = round(F1, 4)
    )
  }
  
  return(out)
}