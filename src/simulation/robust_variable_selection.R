source("src/simulation/generate_data.R")
source("src/workflow/gridded_chi_select.R")
library(cellWise)
library(mlbench)

#' Robust variable selection: DDC cleaning followed by gridded Chi-Squared selection.
#'
#' Run from the repository root: Rscript src/simulation/robust_variable_selection.R
run_robust_variable_selection <- function(
    n = 200,
    epsilon = 0.1,
    shift = 3,
    sigma = 0.5,
    alpha = 0.05,
    seed = 1
) {
    set.seed(seed)

    # ---- Step 1: generate clean Friedman #1 data ----------------------------
    # x1..x5 drive y, x6..x10 are pure noise.
    cat("[1/6] Generating Friedman #1 data (n =", n, ")...\n")
    friedman <- mlbench.friedman1(n = n, sd = 1)
    X_clean <- friedman$x
    colnames(X_clean) <- paste0("x", seq_len(ncol(X_clean)))
    y <- as.numeric(friedman$y)
    true_variables <- paste0("x", 1:5)
    cat(
        "      ",
        nrow(X_clean),
        "samples,",
        ncol(X_clean),
        "variables, epsilon =",
        epsilon,
        "\n"
    )

    # ---- Step 2: cellwise contamination (Alqallaf et al., 2009) -------------
    # Each cell of X is independently replaced with probability epsilon by an outlier drawn from
    # N(mean + shift * sd, (sigma * sd)^2) of its column (shift and sigma in standard deviations).
    cat(
        "[2/6] Contaminating cells (epsilon =",
        epsilon,
        ", shift =",
        shift,
        ", sigma =",
        sigma,
        ")...\n"
    )
    corruption <- introduce_outliers(X_clean, epsilon, shift, sigma)
    X_corrupted <- corruption$corrupted
    corrupted_idx <- corruption$corrupted_idx
    cat("      ", length(corrupted_idx), "cells contaminated\n")

    # ---- Step 3: clean the corrupted data with DDC ---------------------------
    # DDC (Detecting Deviating Cells; Rousseeuw & Van den Bossche, 2018, Technometrics 60(2))
    # flags suspicious cells and replaces them with imputed values (Ximp).
    cat("[3/6] Running DDC on the corrupted data...\n")
    ddc_result <- DDC(X_corrupted, DDCpars = list(silent = TRUE))
    X_imputed <- ddc_result$Ximp
    colnames(X_imputed) <- colnames(X_corrupted)
    cat(
        "      ",
        length(ddc_result$indcells),
        "cells and",
        length(ddc_result$indrows),
        "rows flagged\n"
    )

    # ---- Step 4: gridded Chi-Squared selection on the cleaned data ----------
    # Model-free backward elimination in the spirit of Li, Cook & Nachtsheim (2005),
    # "Model-free variable selection", JRSS-B 67(2), using the gridded Chi-Squared test.
    cat("[4/6] Gridded Chi-Squared selection on DDC-cleaned data...\n")
    selection_robust <- select_variables_w_gridded_chi(
        y,
        X_imputed,
        alpha = alpha,
        seed = seed
    )
    selected_robust <- colnames(X_imputed)[selection_robust$table[1, ]]

    # ---- Step 5 (reference): selection on clean and on corrupted data -------
    cat("[5/6] Reference: selection on clean data...\n")
    selection_clean <- select_variables_w_gridded_chi(
        y,
        X_clean,
        alpha = alpha,
        seed = seed
    )
    cat("      Reference: selection on corrupted data...\n")
    selection_corrupted <- select_variables_w_gridded_chi(
        y,
        X_corrupted,
        alpha = alpha,
        seed = seed
    )
    selected_clean <- colnames(X_clean)[selection_clean$table[1, ]]
    selected_corrupted <- colnames(X_corrupted)[selection_corrupted$table[1, ]]

    show <- function(v) {
        if (length(v) == 0) "(none)" else paste(v, collapse = ", ")
    }

    # ---- Step 6: report -------------------------------------------------------
    cat("[6/6] Results\n")
    cat(
        "Samples:",
        n,
        "| variables:",
        ncol(X_clean),
        "| epsilon:",
        epsilon,
        "\n"
    )
    cat(
        "Corrupted cells:",
        length(corrupted_idx),
        "of",
        length(X_clean),
        "| rows with an outlier:",
        length(corruption$corrupted_rows),
        "of",
        n,
        "\n"
    )
    cat(
        "Rows flagged by DDC:",
        length(ddc_result$indrows),
        "| flagged cells:",
        length(ddc_result$indcells),
        "\n\n"
    )
    cat(
        "True variables:                 ",
        show(true_variables),
        "\n"
    )
    cat(
        "Selected (clean data):          ",
        show(selected_clean),
        "\n"
    )
    cat(
        "Selected (corrupted data):      ",
        show(selected_corrupted),
        "\n"
    )
    cat(
        "Selected (DDC + gridded chi^2): ",
        show(selected_robust),
        "\n"
    )

    invisible(list(
        y = y,
        X_clean = X_clean,
        X_corrupted = X_corrupted,
        X_imputed = X_imputed,
        corrupted_idx = corrupted_idx,
        corrupted_cells = corruption$corrupted_cells,
        corrupted_rows = corruption$corrupted_rows,
        ddc = ddc_result,
        true_variables = true_variables,
        selected_clean = selected_clean,
        selected_corrupted = selected_corrupted,
        selected_robust = selected_robust
    ))
}

run_robust_variable_selection()
