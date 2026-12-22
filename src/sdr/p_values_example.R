source("src/sdr/gridded_chi_example.R")
source("bsc_backup/methods/gridded_chi_squared.R")

data <- generate_gridded_chi_data()
seed <- 1

# Everything printed below goes to the console and to this text file.
dir.create("src/out", recursive = TRUE, showWarnings = FALSE)
output_file <- "src/out/p_values_example.txt"
sink(output_file, split = TRUE)
on_error_close_sink <- options(error = function() {
    while (sink.number() > 0) {
        sink()
    }
})

# Same binning and test as bsc_backup/methods/gridded_chi_squared.R:
# equal-width cuts over the data range, Monte Carlo fallback on warnings.
gridded_chi_pvalue <- function(u, v, k) {
    cuts <- function(x) seq(min(x), max(x), length.out = k + 1)
    counts <- table(
        cut(v, breaks = cuts(v), include.lowest = TRUE),
        cut(u, breaks = cuts(u), include.lowest = TRUE)
    )
    counts <- counts[rowSums(counts) > 0, colSums(counts) > 0, drop = FALSE]
    if (nrow(counts) < 2 || ncol(counts) < 2) {
        return(NA_real_)
    }
    # Same row order as create_contingency_table(); it affects the Monte Carlo draws.
    counts <- counts[nrow(counts):1, , drop = FALSE]
    tryCatch(
        chisq.test(counts)$p.value,
        warning = function(w) {
            suppressWarnings(
                chisq.test(counts, simulate.p.value = TRUE)$p.value
            )
        }
    )
}

# Each active predictor is tested against y given the other active predictors.
predictors <- c("x1", "x2")
k_values <- 2:10
alpha <- 0.05

residuals_for <- function(name, active) {
    others <- setdiff(active, name)
    if (length(others) == 0) {
        return(list(
            x = data[[name]] - mean(data[[name]]),
            y = data$y - mean(data$y)
        ))
    }
    z <- as.matrix(data[others])
    list(x = get_ols_res(data[[name]], z), y = get_ols_res(data$y, z))
}

active <- predictors
step <- 0

# LaTeX tabular of the p-values per k, a double rule, then the Q1 row.
latex_p_value_table <- function(p_values, first_quartiles) {
    fmt <- function(p) {
        if (is.na(p)) {
            return("--")
        }
        text <- formatC(p, format = "g", digits = 4)
        if (grepl("e", text)) {
            parts <- strsplit(text, "e")[[1]]
            text <- sprintf(
                "%s \\times 10^{%d}",
                parts[1],
                as.integer(parts[2])
            )
        }
        paste0("$", text, "$")
    }
    row <- function(label, values) {
        paste0(
            label,
            " & ",
            paste(vapply(values, fmt, ""), collapse = " & "),
            " \\\\"
        )
    }
    columns <- vapply(
        colnames(p_values),
        function(name) {
            sprintf(
                "$\\mathbf{%s}_{%s}$",
                substr(name, 1, 1),
                substring(name, 2)
            )
        },
        ""
    )
    k_labels <- sub("k = ", "", rownames(p_values))
    lines <- c(
        paste0("\\begin{tabular}{c", strrep("c", length(columns)), "}"),
        "\\hline",
        paste0("$k$ & ", paste(columns, collapse = " & "), " \\\\"),
        "\\hline",
        vapply(
            seq_along(k_labels),
            function(i) row(k_labels[i], p_values[i, ]),
            ""
        ),
        "\\hline\\hline",
        row("$Q_1$", first_quartiles),
        "\\hline",
        "\\end{tabular}"
    )
    cat(lines, sep = "\n")
}

# Stops if any predictor's quartile differs from gridded_chi_squared() in bsc_backup.
check_quartiles_match_reference <- function(first_quartiles, active) {
    for (name in active) {
        r <- residuals_for(name, active)
        set.seed(seed)
        reference <- gridded_chi_squared(
            r$x,
            r$y,
            K = max(k_values),
            verbose = FALSE
        )
        stopifnot(isTRUE(all.equal(
            unname(first_quartiles[[name]]),
            unname(reference)
        )))
    }
    invisible(TRUE)
}

repeat {
    step <- step + 1
    cat(sprintf("\n=== Step %d: active = {%s} ===\n", step, toString(active)))

    p_values <- sapply(active, function(name) {
        r <- residuals_for(name, active)
        set.seed(seed)
        sapply(k_values, function(k) gridded_chi_pvalue(r$x, r$y, k))
    })
    p_values <- matrix(
        p_values,
        ncol = length(active),
        dimnames = list(
            paste0("k = ", k_values),
            active
        )
    )
    print(signif(p_values, 4))

    first_quartiles <- apply(p_values, 2, quantile, probs = 0.25, na.rm = TRUE)
    cat("\nFirst quartile of p-values:\n")
    print(signif(first_quartiles, 4))

    cat("\nLaTeX table:\n")
    latex_p_value_table(p_values, first_quartiles)
    cat("\n")
    # The quartile must match gridded_chi_squared() from bsc_backup.
    check_quartiles_match_reference(first_quartiles, active)
    cat("Assertion passed: quartiles match gridded_chi_squared().\n")

    # Drop the predictor with the largest quartile p-value if it is not significant.
    weakest <- names(which.max(first_quartiles))
    if (first_quartiles[[weakest]] < alpha) {
        cat(sprintf(
            "Remove nothing: all quartile p-values < %.2f (largest: %s, p = %.4g).\n",
            alpha,
            weakest,
            first_quartiles[[weakest]]
        ))
        break
    }
    cat(sprintf(
        "Remove %s (quartile p = %.4g >= %.2f).\n",
        weakest,
        first_quartiles[[weakest]],
        alpha
    ))
    active <- setdiff(active, weakest)
    if (length(active) == 0) {
        break
    }
}

cat("\nConclusion:\n")
if (length(active) == 0) {
    cat("No predictor is related to y.\n")
} else {
    cat(sprintf(
        "Selected predictors: %s. Removed: %s.\n",
        toString(active),
        if (length(setdiff(predictors, active)) == 0) {
            "none"
        } else {
            toString(setdiff(predictors, active))
        }
    ))
}

sink()
options(on_error_close_sink)
message("Saved output to ", output_file)
