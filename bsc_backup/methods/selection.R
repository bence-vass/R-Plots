#' Performs feature selection using conditional independence testing via gridded Chi-Squared test.
#'
#' Evaluates whether each feature in X provides unique predictive information about y 
#' given all other remaining features, using residualized vectors obtained through OLS.
#'
#' @param y Vector or single-column matrix representing the continuous target variable.
#' @param X Matrix or data frame containing predictor variables.
#' @param simulate Logical; whether to compute p-values by Monte Carlo simulation in gridded Chi-Squared test (default = TRUE).
#' @param variableToPlot Character vector or list of predictor column names for which plotting should be enabled.
#'
#' @return A list containing:
#'   \item{table}{1-row matrix of boolean selection flags per feature.}
#'   \item{mode}{Method name string ("gridded_chi_squared").}
#'   \item{explanation}{Brief narrative summary of selection criteria.}
#'   \item{H0}{Null hypothesis description.}
#' ==========================================================================================================
select_variables_w_gridded_chi = function(
    y, X, 
    simulate = TRUE,
    variableToPlot = NULL
){
  
  # Track indices of features identified as conditionally independent from y
  removed_cols = c()
  
  if (is.list(variableToPlot)) {
    variableToPlot = unlist(variableToPlot, use.names = FALSE)
  }
  
  # Iteratively evaluate each predictor variable
  for (i in 1:ncol(X)) { 
    
    # Isolate current predictor candidate (x1) and remaining active predictors (X2)
    x1 = X[, i]
    X2 = X[, -c(i, removed_cols)]
    
    # Calculate OLS residuals to isolate unique variance not explained by remaining covariates (X2)
    e12 = get_ols_res(x1, X2)
    ey2 = get_ols_res(y, X2)
    
    col_name = if (!is.null(colnames(X))) colnames(X)[i] else paste0("V", i)
    plotFlag = !is.null(variableToPlot) && col_name %in% variableToPlot
    
    # Test for conditional independence between x1 and y given X2
    score = gridded_chi_squared(e12, ey2, verbose = FALSE, simulate = simulate, plotFlag = plotFlag)
    
    if (score < 0.05) {
      # Reject H0: x1 contains unique predictive information about y given X2
    } else {
      # Accept H0: x1 is conditionally independent of y given X2 (redundant feature)
      removed_cols = c(removed_cols, i)
    }
    
  }
  
  # Construct selection logical vector
  indices = 1:ncol(X)
  selection_row = !(indices %in% removed_cols)
  
  # Format final output as a named 1-row matrix
  selection_table = matrix(selection_row, nrow = 1, dimnames = list("Selected", colnames(X)))
  
  return(list(
    table = selection_table,
    mode = "gridded_chi_squared",
    explanation = "Selected features are conditionally dependent on y given remaining predictors",
    H0 = "x1 and y are conditionally independent given X2"
  ))
}


#' Performs backward stepwise feature selection using Information Criteria (AIC or BIC).
#'
#' Fits a full linear regression model and sequentially removes features to minimize 
#' the specified information criterion.
#'
#' @param y Vector or single-column matrix representing the response variable.
#' @param X Matrix or data frame containing the predictor variables.
#' @param mode Character string specifying the information criterion: "AIC" or "BIC" (default = "AIC").
#'
#' @return A list containing:
#'   \item{table}{1-row matrix of boolean selection flags per feature.}
#'   \item{mode}{The information criterion used.}
#'   \item{penalty}{String representation of the penalty multiplier applied.}
#'   \item{model}{The final step-reduced \code{lm} model object.}
#'   \item{explanation}{Brief narrative summary of selection criteria.}
#'   \item{H0}{Null hypothesis description.}
#' ==========================================================================================================
select_variables_information_crit = function(
    y, X, mode = "AIC"
){
  
  # Convert predictor set to data frame format
  df = as.data.frame(X)
  
  # Fit full linear regression model with all features
  model_full = lm(y ~ ., data = df)
  
  # Set model penalty multiplier k according to chosen criterion
  if (mode == "AIC") {
    k = 2
    k_str = "2"
  } else if (mode == "BIC") {
    n = nrow(df)
    k = log(n)
    k_str = "log(n)"
  } else {
    stop("Mode must be 'AIC' or 'BIC'")
  }
  
  # Perform backward stepwise feature elimination based on penalty k
  selected_model = step(model_full, direction = "backward", k = k, trace = 0)
  
  # Map selected model coefficients back to full feature list
  selected_cols = colnames(df) %in% names(coef(selected_model))
  
  # Format boolean selection map into a 1-row matrix
  selection_table = matrix(selected_cols, nrow = 1, dimnames = list("Selected", colnames(df)))
  
  return(list(
    table = selection_table,
    mode = mode,
    penalty = k_str,
    model = selected_model,
    explanation = "Best model found by minimizing the information criterion",
    H0 = "N/A ( selection is based on relative model quality )"
  ))
}


#' Performs feature selection based on individual coefficient t-test p-values.
#'
#' Fits a full linear regression model and selects features whose individual 
#' t-test p-values are statistically significant at alpha = 0.05.
#'
#' @param y Vector or single-column matrix representing the response variable.
#' @param X Matrix or data frame containing predictor variables.
#'
#' @return A list containing:
#'   \item{table}{1-row matrix of boolean selection flags per feature.}
#'   \item{mode}{Method name string ("t-test").}
#'   \item{model}{The full \code{lm} model object.}
#'   \item{explanation}{Brief description of selection logic.}
#'   \item{H0}{Null hypothesis definition for individual coefficients.}
#' ==========================================================================================================
select_variables_t_test = function(
    y, X
){
  
  # Convert input predictor matrix to data frame
  df = as.data.frame(X)
  
  # Fit full linear regression model
  m = lm(y ~ ., data = df)
  
  # Extract individual coefficient p-values from regression summary
  p_values = summary(m)$coefficients[, "Pr(>|t|)"]
  
  # Evaluate statistical significance for each feature (ignoring intercept)
  selected_cols = c()
  for (i in 2:length(p_values)) {
    val = ( p_values[i] < 0.05 ) 
    selected_cols = c(selected_cols, val)
  }
  
  # Format result into a named 1-row matrix
  selection_table = matrix(selected_cols, nrow = 1, dimnames = list("Selected", colnames(df)))
  
  return(list(
    table = selection_table,
    mode = "t-test",
    model = m,
    explanation = "Selected Features have non-zero coefficients ( stat significat according to t-test )",
    H0 = "The coefficent is zero"
  ))
}