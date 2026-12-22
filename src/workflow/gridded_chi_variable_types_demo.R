# Demonstrates the gridded Chi-Squared test for the three variable-type combinations
# (categorical vs categorical, continuous vs categorical, continuous vs continuous),
# each for a related and an unrelated pair, in one 2x3 plot at grid size k = 5.
# Run from the repository root: Rscript src/workflow/gridded_chi_variable_types_demo.R

source("bsc_backup/methods/gridded_chi_squared.R")

K <- 10
SEED <- 42
output_dir <- "src/out"
if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
}
output_file <- file.path(output_dir, "gridded_chi_variable_types.png")

# Categorical levels are used as they are and are not binned, so for categorical vs
# categorical every k gives the same table and therefore the same p-value.
generate_demo_data <- function(n = 300, seed = SEED) {
    set.seed(seed)

    season <- sample(
        c("winter", "spring", "summer", "autumn"),
        n,
        replace = TRUE
    )
    weather_probs <- list(
        winter = c(rain = 0.2, sun = 0.1, snow = 0.7),
        spring = c(rain = 0.5, sun = 0.4, snow = 0.1),
        summer = c(rain = 0.1, sun = 0.85, snow = 0.05),
        autumn = c(rain = 0.6, sun = 0.25, snow = 0.15)
    )
    weather_related <- vapply(
        season,
        function(s) {
            sample(names(weather_probs[[s]]), 1, prob = weather_probs[[s]])
        },
        character(1)
    )
    weather_unrelated <- sample(c("rain", "sun", "snow"), n, replace = TRUE)

    group <- sample(c("A", "B", "C"), n, replace = TRUE)
    group_mean <- c(A = 0, B = 2, C = 4)
    measurement_related <- rnorm(n, mean = group_mean[group], sd = 1)
    measurement_unrelated <- rnorm(n, mean = 2, sd = 2)

    # Nonlinear dependence: zero linear correlation but clearly related
    x <- runif(n, -3, 3)
    y_related <- x^2 + rnorm(n, sd = 1)
    y_unrelated <- rnorm(n, sd = 2)

    list(
        related = list(
            cat_cat = list(u = season, v = weather_related),
            cont_cat = list(u = group, v = measurement_related),
            cont_cont = list(u = x, v = y_related)
        ),
        unrelated = list(
            cat_cat = list(u = season, v = weather_unrelated),
            cont_cat = list(u = group, v = measurement_unrelated),
            cont_cont = list(u = x, v = y_unrelated)
        )
    )
}

data <- generate_demo_data()
types <- c(
    cat_cat = "Categorical vs categorical",
    cont_cat = "Continuous vs categorical",
    cont_cont = "Continuous vs continuous"
)

png(output_file, width = 3000, height = 2000, res = 200, bg = "white")
# Outer margins hold the column titles (variable types) and row labels (related / unrelated)
par(mfrow = c(2, 3), oma = c(0, 4, 3, 0))

# mfrow fills row by row: first the related row, then the unrelated row
for (relation in c("related", "unrelated")) {
    for (type in names(types)) {
        case <- data[[relation]][[type]]
        cat(sprintf("\n=== %s, %s ===\n", types[[type]], relation))

        # Test: lower quartile of the p-values over k = 2..K
        p_value <- gridded_chi_squared(
            case$u,
            case$v,
            K = K,
            verbose = TRUE,
            simulate = TRUE,
            seed = SEED
        )
        verdict <- if (is.na(p_value)) {
            "no valid test"
        } else if (p_value < 0.05) {
            "related"
        } else {
            "not related"
        }
        # Two short lines so the title fits inside the narrow categorical panels
        title_text <- sprintf(
            "k = %d\n%s (p = %s)",
            K,
            verdict,
            format(signif(as.numeric(p_value), 3))
        )

        # Plot: the contingency grid at k = 5 only, with the test result as title
        create_contingency_table(
            case$u,
            case$v,
            k = K,
            plotFLAG = TRUE,
            plotTitle = title_text
        )
    }
}

mtext(types, side = 3, outer = TRUE, at = c(1, 3, 5) / 6, font = 2, cex = 1.1)
mtext(
    c("Related", "Unrelated"),
    side = 2,
    outer = TRUE,
    at = c(3, 1) / 4,
    font = 2,
    cex = 1.1,
    line = 1
)
dev.off()

message("Saved PNG to ", output_file)
