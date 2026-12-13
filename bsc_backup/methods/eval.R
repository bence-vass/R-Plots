#' Evaluate Cell-Wise Outlier Detection and Data Imputation Quality
#'
#' @param X_orig Numeric matrix of the ground-truth clean dataset.
#' @param X_corrupted Numeric matrix of the dataset with added noise/outliers.
#' @param X_cleaned Numeric matrix of the dataset after detection & imputation/cleaning.
#' @param outlier_indices Vector of flat 1D element indices for true ground-truth outliers.
#' @param predicted_indices Vector of flat 1D element indices for detected outliers.
#'
#' @return A list containing mask matrices, index comparisons, metrics, and MSE breakdown.
#' ==========================================================================================================
evaluate_imputation_and_detection <- function(
    X_orig, 
    X_corrupted, 
    X_cleaned, 
    outlier_indices, 
    predicted_indices
) {
  
  # --- 1. Dimensions & Structure Setup ---
  n_rows <- nrow(X_orig)
  n_cols <- ncol(X_orig)
  n_total <- n_rows * n_cols
  
  # --- 2. Create 2D Boolean Mask Matrices ---
  true_mask <- matrix(FALSE, nrow = n_rows, ncol = n_cols)
  true_mask[outlier_indices] <- TRUE
  
  detected_mask <- matrix(FALSE, nrow = n_rows, ncol = n_cols)
  detected_mask[predicted_indices] <- TRUE
  
  tp_mask <- true_mask & detected_mask   # Correctly flagged cells
  fp_mask <- !true_mask & detected_mask  # False alarms
  fn_mask <- true_mask & !detected_mask  # Missed outliers
  tn_mask <- !true_mask & !detected_mask # Clean cells kept clean
  
  # Preserving column/row names if present
  if (!is.null(colnames(X_orig))) {
    colnames(true_mask)     <- colnames(X_orig)
    colnames(detected_mask) <- colnames(X_orig)
    colnames(tp_mask)       <- colnames(X_orig)
    colnames(fp_mask)       <- colnames(X_orig)
  }
  
  # --- 3. Index Vector Comparison ---
  tp_indices <- intersect(predicted_indices, outlier_indices)
  fp_indices <- setdiff(predicted_indices, outlier_indices)
  fn_indices <- setdiff(outlier_indices, predicted_indices)
  
  # --- 4. Confusion Matrix & Detection Metrics ---
  TP <- length(tp_indices)
  FP <- length(fp_indices)
  FN <- length(fn_indices)
  TN <- sum(tn_mask)
  
  TPR       <- ifelse((TP + FN) > 0, TP / (TP + FN), 0)
  Precision <- ifelse((TP + FP) > 0, TP / (TP + FP), 0)
  FPR       <- ifelse((FP + TN) > 0, FP / (FP + TN), 0)
  F1        <- ifelse((Precision + TPR) > 0, 2 * (Precision * TPR) / (Precision + TPR), 0)
  
  truth_table <- matrix(
    c(TN, FP, FN, TP),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(Actual = c("Clean", "Outlier"),
                    Predicted = c("Clean", "Outlier"))
  )
  
  # --- 5. Mean Squared Error (MSE) Calculations ---
  clean_indices <- setdiff(seq_len(n_total), outlier_indices)
  
  # Noise baseline error
  mse_corrupted_overall <- mean((X_corrupted - X_orig)^2, na.rm = TRUE)
  
  # Imputation residual errors
  mse_cleaned_overall   <- mean((X_cleaned - X_orig)^2, na.rm = TRUE)
  mse_cleaned_outliers  <- mean((X_cleaned[outlier_indices] - X_orig[outlier_indices])^2, na.rm = TRUE)
  mse_cleaned_clean     <- mean((X_cleaned[clean_indices] - X_orig[clean_indices])^2, na.rm = TRUE)
  
  # --- 6. Return Structured Results ---
  return(list(
    # Matrices
    matrices = list(
      true_mask     = true_mask * 1,
      detected_mask = detected_mask * 1,
      tp_mask       = tp_mask * 1,
      fp_mask       = fp_mask * 1
    ),
    # Indices
    indices = list(
      true_outliers   = outlier_indices,
      predicted       = predicted_indices,
      correct_tp      = tp_indices,
      false_alarms_fp = fp_indices,
      missed_fn       = fn_indices
    ),
    # Detection Metrics
    metrics = list(
      truth_table   = truth_table,
      TP            = TP,
      FP            = FP,
      FN            = FN,
      TN            = TN,
      TPR_pct       = TPR * 100,
      Precision_pct = Precision * 100,
      FPR_pct       = FPR * 100,
      F1_score      = round(F1, 4)
    ),
    # MSE Breakdown
    mse = list(
      corrupted_baseline_mse = mse_corrupted_overall,
      cleaned_overall_mse    = mse_cleaned_overall,
      cleaned_outliers_mse   = mse_cleaned_outliers,
      cleaned_clean_cells_mse= mse_cleaned_clean
    )
  ))
}