source(this.path::here(.. = 1, "plots", "plot_gridded_chi_squared.R"))

#' Fits an Ordinary Least Squares (OLS) linear or polynomial regression
#' model and extracts the model residuals (observed minus predicted values).
#'
#' ==========================================================================================================
get_ols_res <- function(target, predictors_df, ols_order = 1) {
    df <- as.data.frame(predictors_df)

    # Use a response name that cannot clash with a predictor column (e.g. one named "target")
    resp <- ".response"
    while (resp %in% names(df)) {
        resp <- paste0(".", resp)
    }
    df[[resp]] <- as.vector(target)

    # Fit linear or polynomial model
    if (ols_order == 1) {
        model <- lm(stats::reformulate(".", response = resp), data = df)
    } else {
        x_mat <- as.matrix(df[, names(df) != resp, drop = FALSE])
        model <- lm(
            stats::reformulate(
                "poly(x_mat, degree = ols_order, raw = TRUE)",
                response = resp
            ),
            data = df
        )
    }

    return(resid(model))
}


#' Bins numeric vectors into k equal-width intervals or retains existing
#' factor/character levels, returning a cross-tabulation matrix.
#'
#' @param u Vector (numeric, factor, or character) for the column variable.
#' @param v Vector (numeric, factor, or character) for the row variable.
#' @param k Integer specifying the number of bins for numeric variables (default = 2).
#' @param plotFLAG Logical indicating whether to plot the contingency grid (default = FALSE).
#' @param printFlag Logical indicating whether to print the resulting table (default = FALSE).
#' @param plotTitle Optional title for the plot (default = NULL, uses the plot's own title).
#'
#' ==========================================================================================================
create_contingency_table <- function(
    u,
    v,
    k = 2,
    plotFLAG = FALSE,
    printTableFlag = FALSE,
    plotTitle = NULL
) {
    # 1. Input Validation
    if (length(u) != length(v)) {
        stop("Vectors 'u' and 'v' must have the same length.")
    }
    if (!is.numeric(k) || k < 1 || k %% 1 != 0) {
        stop("'k' must be a positive integer larger then 1.")
    }

    # 2. Bin both variables
    res_u <- bin_variable(u, "u", k = k)
    res_v <- bin_variable(v, "v", k = k)

    # 3. Construct contingency table
    grid_table <- table(v_bins = res_v$bins, u_bins = res_u$bins)

    # 4. Optional Plotting
    if (plotFLAG) {
        plot_gridded_chi_squared(
            u,
            v,
            res_u$bins,
            res_v$bins,
            res_u$cuts,
            res_v$cuts,
            grid_table,
            k,
            res_v$is_factor,
            res_u$is_factor,
            plot_title = plotTitle
        )
    }

    # 5. Reverse row order so higher-valued bins appear at the top
    # for both pure numeric/categorical and mixed cases.
    if (nrow(grid_table) > 1) {
        grid_table <- grid_table[nrow(grid_table):1, , drop = FALSE]
    }

    # 6. Optional Printing
    if (printTableFlag) {
        print(grid_table)
    }

    return(grid_table)
}


#' Removes all zero-count rows and columns from a contingency table.
#'
#' @param table Matrix or table object containing cell counts.
#' @return The filtered matrix/table retaining only non-empty rows and columns.
#'
#' ==========================================================================================================
remove_sparse_rows_cols <- function(table) {
    # Identify rows and columns containing at least one non-zero entry
    keep_rows <- rowSums(table != 0) > 0
    keep_cols <- colSums(table != 0) > 0

    # Subset and use drop = FALSE to prevent conversion to a 1D vector
    return(table[keep_rows, keep_cols, drop = FALSE])
}


#' Bins a numeric vector into equal-width intervals or preserves categorical levels.
#'
#' Helper function that processes a single vector: converts numeric variables into
#' k equal-width factor bins, or converts character strings to factors while preserving
#' existing factor levels.
#'
#' @param x Vector (numeric, factor, or character) to be binned or structured.
#' @param var_name Character string representing the variable name (used in error messages).
#' @param k Integer specifying the number of equal-width intervals for numeric data (default = 2).
#'
#' @return A list containing:
#'   \item{bins}{Factor vector of the binned or structured variable.}
#'   \item{cuts}{Numeric cutpoints (for numeric data) or factor levels (for categorical data).}
#'   \item{is_factor}{Logical indicating whether the original input was categorical.}
#' ==========================================================================================================
bin_variable <- function(x, var_name, k = 2) {
    # Check if input is categorical (factor or character vector)
    is_factor <- is.factor(x) || is.character(x)

    if (is_factor) {
        # Retain existing levels if already a factor; preserve order of appearance if character
        if (is.factor(x)) {
            bins <- x
        } else {
            bins <- factor(x, levels = unique(x))
        }
        # Extract unique factor levels as the cut points
        cuts <- levels(bins)
    } else {
        # Non-finite values would give infinite or NaN break points
        if (any(is.infinite(x))) {
            stop(sprintf("'%s' contains infinite values.", var_name))
        }
        if (all(is.na(x))) {
            stop(sprintf("'%s' has no finite values.", var_name))
        }

        # Check for zero variance in continuous data before binning
        if (min(x, na.rm = TRUE) == max(x, na.rm = TRUE)) {
            stop(sprintf("'%s' has zero variance.", var_name))
        }

        # Generate k equal-width breaks spanning from minimum to maximum value
        cuts <- seq(
            min(x, na.rm = TRUE),
            max(x, na.rm = TRUE),
            length.out = k + 1
        )

        # Cut numeric values into intervals using the generated break points
        bins <- cut(x, breaks = cuts, include.lowest = TRUE)
    }

    # Return processed bins, cutpoints/levels, and categorical status indicator
    list(bins = bins, cuts = cuts, is_factor = is_factor)
}
