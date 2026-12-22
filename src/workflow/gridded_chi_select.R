source("bsc_backup/methods/gridded_chi_squared.R")

#' Column names of X, falling back to V1, V2, ... when X is unnamed.
column_labels <- function(X) {
    if (!is.null(colnames(X))) colnames(X) else paste0("V", seq_len(ncol(X)))
}

#' Residuals of v after a first-order OLS fit on the given predictors.
#' With no predictors the residual is just the centred variable.
ols_residuals <- function(v, predictors) {
    if (ncol(predictors) == 0) {
        return(as.vector(v) - mean(v))
    }
    get_ols_res(v, predictors)
}

#' Single test: p-value of y independent of X[, i] given the other active predictors.
#'
#' @param active Integer indices of the predictors still in the model (must include i).
#' @return Lower-quartile gridded Chi-Squared p-value (NA if no valid test could be run).
gridded_chi_pvalue_for_predictor <- function(
    y,
    X,
    i,
    active,
    simulate = TRUE,
    plotFlag = FALSE
) {
    X2 <- X[, setdiff(active, i), drop = FALSE]

    e12 <- ols_residuals(X[, i], X2)
    ey2 <- ols_residuals(y, X2)

    as.numeric(gridded_chi_squared(
        e12,
        ey2,
        verbose = FALSE,
        simulate = simulate,
        plotFlag = plotFlag
    ))
}

#' One stage of backward elimination: p-value of every remaining predictor,
#' each conditioned on all the other remaining predictors.
#'
#' @return Numeric vector of p-values named by column index.
collect_gridded_chi_pvalues <- function(y, X, active, simulate = TRUE) {
    p_values <- vapply(
        active,
        function(i) gridded_chi_pvalue_for_predictor(y, X, i, active, simulate),
        numeric(1)
    )
    names(p_values) <- active
    p_values
}

#' Picks the least significant predictor (largest p-value) if it is not significant.
#' Predictors whose test could not be run (NA) are kept.
#'
#' @return Column index to remove, or NULL when every predictor is significant.
pick_least_significant <- function(p_values, alpha = 0.05) {
    valid <- p_values[!is.na(p_values)]
    if (length(valid) == 0 || max(valid) < alpha) {
        return(NULL)
    }
    as.integer(names(valid)[which.max(valid)])
}

#' Performs feature selection using conditional independence testing via gridded Chi-Squared test.
#'
#' Model-free backward elimination: at each step every remaining feature is tested for
#' independence of y given all other remaining features (OLS residuals + gridded Chi-Squared),
#' and the least significant feature is removed until all remaining ones are significant.
#'
#' @param y Vector or single-column matrix representing the continuous target variable.
#' @param X Matrix or data frame containing predictor variables.
#' @param simulate Logical; whether to compute p-values by Monte Carlo simulation in gridded Chi-Squared test (default = TRUE).
#' @param variableToPlot Character vector or list of predictor column names for which plotting should be enabled.
#' @param alpha Significance level; predictors with p-value >= alpha are eliminated (default = 0.05).
#' @param seed Optional integer; set once before the whole backward elimination so every Monte Carlo
#'   p-value, and therefore the selection, is reproducible. This sets the global RNG state.
#'
#' @return A list containing:
#'   \item{table}{1-row matrix of boolean selection flags per feature.}
#'   \item{mode}{Method name string ("gridded_chi_squared").}
#'   \item{explanation}{Brief narrative summary of selection criteria.}
#'   \item{H0}{Null hypothesis description.}
#' ==========================================================================================================
select_variables_w_gridded_chi <- function(
    y,
    X,
    simulate = TRUE,
    variableToPlot = NULL,
    alpha = 0.05,
    seed = NULL
) {
    if (!is.null(seed)) {
        set.seed(seed)
    }
    if (is.list(variableToPlot)) {
        variableToPlot <- unlist(variableToPlot, use.names = FALSE)
    }

    col_names <- column_labels(X)

    # Model-free backward elimination: start with all predictors, and at each step
    # remove the least significant one until every remaining predictor is significant.
    active <- seq_len(ncol(X))

    while (length(active) > 0) {
        p_values <- collect_gridded_chi_pvalues(y, X, active, simulate)
        to_remove <- pick_least_significant(p_values, alpha)

        if (is.null(to_remove)) {
            break
        }
        active <- setdiff(active, to_remove)
    }

    # Draw the requested plots for the surviving predictors at the final stage
    if (!is.null(variableToPlot)) {
        for (i in active[col_names[active] %in% variableToPlot]) {
            gridded_chi_pvalue_for_predictor(
                y,
                X,
                i,
                active,
                simulate,
                plotFlag = TRUE
            )
        }
    }

    # Construct selection logical vector
    selection_row <- seq_len(ncol(X)) %in% active

    # Format final output as a named 1-row matrix
    selection_table <- matrix(
        selection_row,
        nrow = 1,
        dimnames = list("Selected", colnames(X))
    )

    return(list(
        table = selection_table,
        mode = "gridded_chi_squared",
        explanation = "Selected features are conditionally dependent on y given remaining predictors",
        H0 = "x1 and y are conditionally independent given X2"
    ))
}
