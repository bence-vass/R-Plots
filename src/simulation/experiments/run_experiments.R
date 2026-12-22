source("src/simulation/generate_data.R")
source("src/workflow/gridded_chi_select.R")
source("bsc_backup/methods/eval.R")
library(cellWise)
library(mlbench)

# Runs experiments 1-7, 2b and 1b of src/simulation/simulation.md.
# Run from the repository root: Rscript src/simulation/experiments/run_experiments.R
#
# Output (one folder per experiment, one CSV per scenario, plus a combined CSV):
#   src/simulation/v2/<experiment>/scenario_<id>.csv
#   src/simulation/v2/<experiment>.csv
# Finished scenarios are skipped, so an interrupted run can simply be restarted.

N_REPLICATIONS <- 200
SEED <- 1 # first seed; replication r uses seed SEED + r - 1
PROGRESS_EVERY <- 10 # replications per worker between two progress lines
N_WORKERS <- 20 # parallel worker processes
BATCH_SIZE <- N_WORKERS * PROGRESS_EVERY # replications run (in parallel) before each progress line
OUTPUT_DIR <- "src/simulation/v2"
ALPHA <- 0.05
# TRUE: Monte Carlo p-values whenever the Chi-Squared approximation is unreliable
# (sparse tables); accurate but several times slower. FALSE: asymptotic p-values.
SIMULATE_P_VALUES <- FALSE
ORACLE_CACHE <- new.env() # oracle selections, shared between scenarios with the same clean data
TRUE_VARIABLES <- paste0("x", 1:5)

# ---- Default scenario; every experiment varies some of these ----------------
BASE <- list(
    n = 100,
    extra_noise = 0, # noise variables added on top of the 10 Friedman variables
    noise_sd = 1, # noise sd of y in the Friedman #1 model
    epsilon = 0.1, # cell contamination probability
    shift = 3, # distance of the outlier mean from the column mean, in column sds
    sigma = 0.5, # sd of the outliers, in column sds
    placement = "all", # which X columns may be contaminated: all / informative / noise
    contaminate_y = FALSE, # also contaminate the response
    paradigm = "cellwise" # cellwise or casewise
)

#' Build the table of scenarios for one experiment.
#'
#' Every argument you pass is a setting that this experiment varies, given as a
#' vector of values. All combinations of the vectors become one scenario each
#' (one row). Every setting you do not pass keeps its value from BASE.
#'
#' Example: make_scenarios(epsilon = c(0, 0.1), n = c(100, 200)) gives 4 scenarios
#' (epsilon/n = 0/100, 0.1/100, 0/200, 0.1/200); all other settings equal BASE.
make_scenarios <- function(...) {
    # 1. all combinations of the settings that are varied
    scenarios <- expand.grid(..., stringsAsFactors = FALSE)

    # 2. fill in the settings that are not varied with their default (BASE) value
    not_varied <- setdiff(names(BASE), names(scenarios))
    for (setting in not_varied) {
        scenarios[[setting]] <- BASE[[setting]]
    }

    # 3. number the scenarios so each one gets its own output file
    scenarios$scenario_id <- seq_len(nrow(scenarios))
    scenarios
}

# ---- The seven experiments --------------------------------------------------------
# Each entry: experiment name = table of scenarios (what is varied, and over which values).
EXPERIMENTS <- list(
    # 1. how much contamination? (the clean data is already covered by the oracle pipeline)
    exp1_contamination_level = make_scenarios(
        epsilon = c(0.01, 0.02, 0.05, 0.1, 0.2)
    ),

    # 2. how far away are the outliers? (sigma stays at its default)
    exp2_outlier_size = make_scenarios(
        shift = c(1, 2, 3, 5, 10)
    ),

    # 3. sample size, and with/without 10 extra pure-noise variables
    exp3_sample_size_dimension = make_scenarios(
        n = c(100, 200, 500, 1000),
        extra_noise = c(0, 10)
    ),

    # 4. noise level of the response y
    exp4_response_noise = make_scenarios(
        noise_sd = c(0.5, 1, 2)
    ),

    # 5. which variables are contaminated: all, only x1-x5, or only the noise variables
    exp5_contamination_placement = make_scenarios(
        placement = c("all", "informative", "noise")
    ),

    # 6. is the response y contaminated as well?
    exp6_contaminated_response = make_scenarios(
        contaminate_y = c(FALSE, TRUE)
    ),

    # 7. single outlying cells (cellwise) versus whole outlying rows (casewise); epsilon = 0.05
    # keeps the share of affected rows (about 40%) below one half
    exp7_cellwise_vs_casewise = make_scenarios(
        paradigm = c("cellwise", "casewise"),
        epsilon = 0.05
    ),

    # 2b. finer grid of the outlier distance around the point where DDC starts to detect
    # the outliers (recall jumps between 3 and 5 standard deviations in experiment 2)
    exp2b_outlier_size_fine = make_scenarios(
        shift = c(2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 8)
    ),

    # 1b. contamination level again, but with outliers that DDC detects (shift = 5), so the
    # effect of cleaning is visible; 0.15 and 0.3 are added to find the breakdown point
    exp1b_contamination_level_shift5 = make_scenarios(
        epsilon = c(0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3),
        shift = 5
    )
)

# ---- Step 1: clean data -------------------------------------------------------
#' Friedman #1 data with optional extra pure-noise predictors.
generate_clean_data <- function(scenario) {
    friedman <- mlbench.friedman1(n = scenario$n, sd = scenario$noise_sd)
    X <- friedman$x
    if (scenario$extra_noise > 0) {
        extra <- matrix(
            runif(scenario$n * scenario$extra_noise),
            nrow = scenario$n
        )
        X <- cbind(X, extra)
    }
    colnames(X) <- paste0("x", seq_len(ncol(X)))
    list(X = X, y = as.numeric(friedman$y))
}

# ---- Step 2: contamination ------------------------------------------------------
#' Columns of X that may be contaminated for a given placement.
contaminable_columns <- function(placement, p) {
    switch(
        placement,
        all = seq_len(p),
        informative = 1:5,
        noise = 6:p
    )
}

#' Contaminate X (and optionally y), return corrupted data and the truth about the cells.
contaminate <- function(X, y, scenario) {
    columns <- contaminable_columns(scenario$placement, ncol(X))

    if (scenario$paradigm == "cellwise") {
        corruption <- introduce_outliers(
            X,
            scenario$epsilon,
            scenario$shift,
            scenario$sigma,
            columns
        )
    } else {
        # same expected share of affected rows as the cellwise model
        row_prob <- 1 - (1 - scenario$epsilon)^length(columns)
        corruption <- introduce_casewise_outliers(
            X,
            row_prob,
            scenario$shift,
            scenario$sigma,
            columns
        )
    }

    y_corrupted <- y
    y_cells <- rep(FALSE, length(y))
    if (scenario$contaminate_y) {
        # outlying y values live on the scale of y itself
        y_cells <- runif(length(y)) < scenario$epsilon
        y_corrupted[y_cells] <- rnorm(
            sum(y_cells),
            mean = mean(y) + scenario$shift * sd(y),
            sd = scenario$sigma * sd(y)
        )
    }

    list(
        X = corruption$corrupted,
        y = y_corrupted,
        cells = cbind(corruption$corrupted_cells, y = y_cells)
    )
}

# ---- Step 3: DDC cleaning ---------------------------------------------------------
#' DDC (Rousseeuw & Van den Bossche, 2018) on X, or on [X, y] when y is contaminated.
#' Falls back to the corrupted data if DDC fails.
clean_with_ddc <- function(X, y, include_y) {
    data <- if (include_y) cbind(X, y = y) else X
    ddc <- tryCatch(
        DDC(data, DDCpars = list(silent = TRUE)),
        error = function(e) NULL
    )
    if (is.null(ddc)) {
        return(list(
            X = X,
            y = y,
            flagged = matrix(FALSE, nrow(data), ncol(data)),
            failed = TRUE
        ))
    }

    flagged <- matrix(FALSE, nrow(data), ncol(data))
    flagged[ddc$indcells] <- TRUE
    if (length(ddc$indrows) > 0) {
        flagged[ddc$indrows, ] <- TRUE
    }

    imputed <- ddc$Ximp
    list(
        X = imputed[, seq_len(ncol(X)), drop = FALSE],
        y = if (include_y) as.numeric(imputed[, ncol(X) + 1]) else y,
        flagged = flagged,
        failed = FALSE
    )
}

# ---- Step 4: gridded Chi-Squared selection ----------------------------------------
#' Names of the selected variables; NA marks a failed run (counted as an empty selection).
select_variables <- function(y, X, seed) {
    result <- tryCatch(
        select_variables_w_gridded_chi(
            y,
            X,
            simulate = SIMULATE_P_VALUES,
            alpha = ALPHA,
            seed = seed
        ),
        error = function(e) NULL
    )
    if (is.null(result)) {
        return(list(selected = character(0), failed = TRUE))
    }
    list(selected = colnames(X)[result$table[1, ]], failed = FALSE)
}

# ---- Step 5: metrics ------------------------------------------------------------------
selection_metrics <- function(selected, p, oracle_selected) {
    tp <- length(intersect(selected, TRUE_VARIABLES))
    fp <- length(setdiff(selected, TRUE_VARIABLES))
    fn <- length(setdiff(TRUE_VARIABLES, selected))
    union_size <- length(union(selected, oracle_selected))

    data.frame(
        selected = paste(selected, collapse = " "),
        tp = tp,
        fp = fp,
        fn = fn,
        tpr = tp / length(TRUE_VARIABLES),
        fpr = fp / (p - length(TRUE_VARIABLES)),
        f1 = if (2 * tp + fp + fn == 0) 0 else 2 * tp / (2 * tp + fp + fn),
        exact_recovery = as.integer(setequal(selected, TRUE_VARIABLES)),
        jaccard_vs_oracle = if (union_size == 0) {
            1
        } else {
            length(intersect(selected, oracle_selected)) / union_size
        }
    )
}

# ---- Step 6: one replication --------------------------------------------------------
#' One replication: identical data for the oracle, non-robust and robust pipelines.
run_replication <- function(scenario, replication, experiment = NA_character_) {
    seed <- SEED + replication - 1
    set.seed(seed)

    clean <- generate_clean_data(scenario)
    corrupted <- contaminate(clean$X, clean$y, scenario)
    p <- ncol(clean$X)

    # The oracle only depends on the clean data, so it is computed once and reused by
    # every scenario that shares n, extra_noise and noise_sd (same replication = same data).
    oracle_key <- paste(
        scenario$n,
        scenario$extra_noise,
        scenario$noise_sd,
        seed,
        sep = "_"
    )
    if (is.null(ORACLE_CACHE[[oracle_key]])) {
        time_oracle <- system.time(
            oracle <- select_variables(clean$y, clean$X, seed)
        )[["elapsed"]]
        ORACLE_CACHE[[oracle_key]] <- list(result = oracle, time = time_oracle)
    }
    oracle <- ORACLE_CACHE[[oracle_key]]$result
    time_oracle <- ORACLE_CACHE[[oracle_key]]$time
    time_nonrobust <- system.time(
        nonrobust <- select_variables(corrupted$y, corrupted$X, seed)
    )[["elapsed"]]

    time_robust <- system.time({
        cleaned <- clean_with_ddc(
            corrupted$X,
            corrupted$y,
            scenario$contaminate_y
        )
        robust <- select_variables(cleaned$y, cleaned$X, seed)
    })[["elapsed"]]

    # DDC quality on the X cells: detection metrics and imputation error, from the existing evaluator
    x_cells <- corrupted$cells[, seq_len(p), drop = FALSE]
    ddc_eval <- evaluate_imputation_and_detection(
        X_orig = clean$X,
        X_corrupted = corrupted$X,
        X_cleaned = cleaned$X,
        outlier_indices = which(x_cells),
        predicted_indices = which(cleaned$flagged[, seq_len(p), drop = FALSE])
    )

    rows <- rbind(
        cbind(
            pipeline = "oracle",
            selection_metrics(oracle$selected, p, oracle$selected),
            runtime = time_oracle,
            failed = oracle$failed
        ),
        cbind(
            pipeline = "nonrobust",
            selection_metrics(nonrobust$selected, p, oracle$selected),
            runtime = time_nonrobust,
            failed = nonrobust$failed
        ),
        cbind(
            pipeline = "robust",
            selection_metrics(robust$selected, p, oracle$selected),
            runtime = time_robust,
            failed = robust$failed || cleaned$failed
        )
    )

    is_robust <- rows$pipeline == "robust"
    rows$ddc_precision <- ifelse(
        is_robust,
        ddc_eval$metrics$Precision_pct / 100,
        NA
    )
    rows$ddc_recall <- ifelse(is_robust, ddc_eval$metrics$TPR_pct / 100, NA)
    rows$ddc_flagged_cells <- ifelse(
        is_robust,
        length(ddc_eval$indices$predicted),
        NA
    )
    rows$imputation_mse <- ifelse(
        is_robust,
        ddc_eval$mse$cleaned_outliers_mse,
        NA
    )
    rows$contaminated_cells <- sum(corrupted$cells)
    rows$contaminated_rows <- sum(rowSums(corrupted$cells) > 0)
    rows$replication <- replication
    rows$seed <- seed
    rows$n_variables <- p
    rows$alpha <- ALPHA
    rows$simulate <- SIMULATE_P_VALUES
    rows$n_replications <- N_REPLICATIONS
    rows$true_variables <- paste(TRUE_VARIABLES, collapse = " ")
    rows$r_version <- R.version.string
    rows <- cbind(experiment = experiment, rows)

    cbind(scenario[rep(1, nrow(rows)), ], rows, row.names = NULL)
}

EXPERIMENT_DESCRIPTIONS <- c(
    exp1_contamination_level = "Varies the cell contamination probability epsilon. Shows how quickly the non-robust selection breaks down and where DDC stops matching the oracle (the oracle pipeline is the uncontaminated reference).",
    exp2_outlier_size = "Varies the outlier distance (shift) from the column mean, in column standard deviations; the spread sigma stays at its default. Shows which outliers hurt the non-robust selection and which ones DDC can still detect.",
    exp3_sample_size_dimension = "Varies the sample size n and adds extra pure-noise variables (extra_noise). Checks scaling of the test power and of DDC with n and p.",
    exp4_response_noise = "Varies the noise sd of y in the Friedman #1 model. Checks how the benefit of cleaning depends on the signal-to-noise ratio.",
    exp5_contamination_placement = "Contaminates all, only the informative (x1-x5) or only the noise (x6-x10) variables. Shows whether damage comes from masking signal or from creating spurious dependence.",
    exp6_contaminated_response = "Optionally contaminates the response y too; DDC is then run on [X, y] jointly.",
    exp7_cellwise_vs_casewise = "Compares cellwise contamination with casewise (whole-row) contamination at the same expected share of affected rows.",
    exp2b_outlier_size_fine = "Finer grid of the outlier distance (shift, 2 to 8 standard deviations) to locate where DDC starts to detect the outliers and the cleaning starts to help.",
    exp1b_contamination_level_shift5 = "Contamination level epsilon (0.01 to 0.3) with outliers at 5 standard deviations, which DDC detects reliably (experiment 2). Shows the effect of cleaning at different contamination levels and where DDC breaks down."
)

COLUMN_DICTIONARY <- c(
    experiment = "Experiment name.",
    scenario_id = "Scenario number within the experiment.",
    n = "Sample size.",
    extra_noise = "Pure-noise variables added on top of the 10 Friedman #1 variables.",
    noise_sd = "Noise sd of y in the Friedman #1 model.",
    epsilon = "Cellwise contamination probability (Alqallaf et al., 2009); for casewise, the row probability is 1 - (1 - epsilon)^(number of contaminable columns).",
    shift = "Distance of the outlier mean from the column mean, in column standard deviations (outliers ~ N(mean + shift * sd, (sigma * sd)^2); the same for y).",
    sigma = "Sd of the outliers, in column standard deviations.",
    placement = "Which X columns may be contaminated: all, informative (x1-x5) or noise (x6 onwards).",
    contaminate_y = "Whether the response was also contaminated (DDC then runs on [X, y]).",
    paradigm = "cellwise or casewise contamination.",
    n_variables = "Number of predictors p.",
    alpha = "Significance level of the gridded Chi-Squared backward elimination.",
    simulate = "Whether Monte Carlo p-values were used for sparse tables (FALSE = asymptotic p-values).",
    n_replications = "Replications per scenario.",
    true_variables = "Variables that truly drive y.",
    pipeline = "oracle = clean data; nonrobust = corrupted data; robust = DDC-cleaned data. All use gridded Chi-Squared selection.",
    selected = "Space-separated names of the selected variables.",
    tp = "True variables selected.",
    fp = "Noise variables selected.",
    fn = "True variables missed.",
    tpr = "tp / number of true variables.",
    fpr = "fp / number of noise variables.",
    f1 = "2tp / (2tp + fp + fn).",
    exact_recovery = "1 if the selection equals the true set exactly.",
    jaccard_vs_oracle = "Jaccard index between this selection and the oracle selection.",
    runtime = "Elapsed seconds of the pipeline (robust includes DDC).",
    failed = "TRUE if the selection or DDC raised an error (counted as an empty selection / no cleaning).",
    ddc_precision = "Robust rows only: share of DDC-flagged cells that are truly contaminated.",
    ddc_recall = "Robust rows only: share of truly contaminated cells that DDC flagged.",
    ddc_flagged_cells = "Robust rows only: number of cells flagged by DDC (whole rows flagged count all their cells).",
    imputation_mse = "Robust rows only: mean squared error of the DDC-imputed X cells vs. the original, over contaminated cells.",
    contaminated_cells = "Number of contaminated cells (in X, plus y if contaminated).",
    contaminated_rows = "Number of rows with at least one contaminated cell.",
    replication = "Replication number within the scenario.",
    seed = "Random seed used for this replication (SEED + replication - 1, SEED = 1); identical across pipelines and scenarios, so data are paired.",
    r_version = "R version used."
)

#' Explanation file next to the combined CSV: what was run, the setup, and a column dictionary.
write_explanation <- function(name, scenarios) {
    # settings that have the same value in every scenario of this experiment
    constant_settings <- names(BASE)[vapply(
        names(BASE),
        function(b) length(unique(scenarios[[b]])) == 1,
        logical(1)
    )]
    constant_values <- vapply(
        constant_settings,
        function(b) as.character(scenarios[[b]][1]),
        character(1)
    )
    lines <- c(
        paste0("# ", name),
        "",
        EXPERIMENT_DESCRIPTIONS[[name]],
        "",
        "## Setup",
        "",
        "- Data: Friedman #1 (x1-x5 informative, remaining variables noise), predictors uniform on [0, 1]",
        "- Contamination: cellwise paradigm of Alqallaf, Van Aelst, Yohai & Zamar (2009), X_tilde = (1 - B) X + B Z, B ~ Bernoulli(epsilon), Z ~ N(mean + shift * sd, (sigma * sd)^2) per column",
        "- Cleaning: DDC (Rousseeuw & Van den Bossche, 2018)",
        "- Selection: model-free backward elimination (Li, Cook & Nachtsheim, 2005) with the gridded Chi-Squared test",
        paste0("- Significance level alpha: ", ALPHA),
        paste0("- Monte Carlo p-values (simulate): ", SIMULATE_P_VALUES),
        paste0(
            "- Replications per scenario: ",
            N_REPLICATIONS,
            " (seed = ",
            SEED,
            " + replication - 1)"
        ),
        paste0("- Scenarios: ", nrow(scenarios)),
        paste0(
            "- Created: ",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
            ", ",
            R.version.string
        ),
        "- Each scenario x replication has 3 rows in the CSV, one per pipeline",
        "",
        "## Settings that are the same in all scenarios of this experiment",
        "",
        paste0("- ", constant_settings, " = ", constant_values),
        "",
        "## Varied in this experiment",
        "",
        paste0(
            "- ",
            names(BASE)[sapply(names(BASE), function(b) {
                length(unique(scenarios[[b]])) > 1
            })]
        ),
        "",
        "## Columns",
        "",
        paste0("- `", names(COLUMN_DICTIONARY), "`: ", COLUMN_DICTIONARY)
    )
    writeLines(lines, file.path(OUTPUT_DIR, paste0(name, "_explanation.md")))
}

# ---- Step 7: run all experiments and save ---------------------------------------------
#' Row-binds data frames that may have different columns; missing columns become NA.
bind_rows_fill <- function(frames) {
    all_columns <- unique(unlist(lapply(frames, names)))
    frames <- lapply(frames, function(frame) {
        for (column in setdiff(all_columns, names(frame))) {
            frame[[column]] <- NA
        }
        frame[all_columns]
    })
    do.call(rbind, frames)
}

#' Output file of a scenario: scenario_01.csv, scenario_02.csv, ... in the experiment folder.
#' A scenario whose file already exists is skipped.
scenario_file_path <- function(experiment_dir, scenario_id) {
    file.path(experiment_dir, sprintf("scenario_%02d.csv", scenario_id))
}

# Progress bookkeeping: replications still to run across all experiments (scenarios with
# matching saved results are skipped), how many are done, and when the run started.
count_pending_replications <- function() {
    pending <- 0
    for (name in names(EXPERIMENTS)) {
        scenarios <- EXPERIMENTS[[name]]
        for (id in scenarios$scenario_id) {
            if (
                !file.exists(scenario_file_path(
                    file.path(OUTPUT_DIR, name),
                    id
                ))
            ) {
                pending <- pending + N_REPLICATIONS
            }
        }
    }
    pending
}

progress <- new.env()
progress$total <- count_pending_replications()
progress$done <- 0
progress$start <- Sys.time()

#' Seconds as H:MM:SS.
format_duration <- function(seconds) {
    seconds <- round(seconds)
    sprintf(
        "%d:%02d:%02d",
        seconds %/% 3600,
        (seconds %% 3600) %/% 60,
        seconds %% 60
    )
}

#' One progress line: overall percentage, elapsed time and estimated time left.
print_progress <- function(name, s, n_scenarios, r) {
    elapsed <- as.numeric(difftime(Sys.time(), progress$start, units = "secs"))
    eta <- if (progress$done > 0) {
        elapsed / progress$done * (progress$total - progress$done)
    } else {
        NA
    }
    cat(sprintf(
        "      [%s] scenario %d/%d, replication %d/%d | overall %d/%d (%.1f%%) | elapsed %s | ETA %s\n",
        name,
        s,
        n_scenarios,
        r,
        N_REPLICATIONS,
        progress$done,
        progress$total,
        100 * progress$done / max(progress$total, 1),
        format_duration(elapsed),
        if (is.na(eta)) "?" else format_duration(eta)
    ))
}

run_experiment <- function(name, scenarios) {
    experiment_dir <- file.path(OUTPUT_DIR, name)
    dir.create(experiment_dir, recursive = TRUE, showWarnings = FALSE)
    cat(sprintf("\n=== %s (%d scenarios) ===\n", name, nrow(scenarios)))

    scenario_files <- character(nrow(scenarios))

    for (s in seq_len(nrow(scenarios))) {
        scenario <- scenarios[s, ]
        file <- scenario_file_path(experiment_dir, scenario$scenario_id)
        scenario_files[s] <- file
        if (file.exists(file)) {
            cat(sprintf(
                "[%s] scenario %d/%d already done (%s), skipping\n",
                name,
                s,
                nrow(scenarios),
                basename(file)
            ))
            next
        }
        cat(sprintf(
            "[%s] scenario %d/%d: %s\n",
            name,
            s,
            nrow(scenarios),
            paste(names(scenario), unlist(scenario), sep = "=", collapse = ", ")
        ))

        # Replications run in batches so that progress can be printed between batches. Inside a
        # batch the replications are split over the workers; the split is the same for every
        # scenario, so each worker meets the same replications again and reuses its cached oracle.
        results <- list()
        batches <- split(
            seq_len(N_REPLICATIONS),
            ceiling(seq_len(N_REPLICATIONS) / BATCH_SIZE)
        )
        for (batch in batches) {
            batch_results <- if (is.null(CLUSTER)) {
                lapply(
                    batch,
                    run_replication,
                    scenario = scenario,
                    experiment = name
                )
            } else {
                parallel::parLapply(
                    CLUSTER,
                    batch,
                    run_replication,
                    scenario = scenario,
                    experiment = name
                )
            }
            results <- c(results, batch_results)
            progress$done <- progress$done + length(batch)
            print_progress(name, s, nrow(scenarios), max(batch))
        }
        write.csv(do.call(rbind, results), file, row.names = FALSE)
        cat(sprintf(
            "[%s] scenario %d/%d saved to %s\n",
            name,
            s,
            nrow(scenarios),
            file
        ))
    }

    # combine the files of the current scenarios; files from older versions may lack
    # some columns (e.g. seed, simulate), which are filled with NA
    combined <- bind_rows_fill(
        lapply(scenario_files, read.csv, stringsAsFactors = FALSE)
    )
    write.csv(
        combined,
        file.path(OUTPUT_DIR, paste0(name, ".csv")),
        row.names = FALSE
    )
    write_explanation(name, scenarios)
    cat(sprintf("[%s] saved %d rows to %s.csv\n", name, nrow(combined), name))
}

# ---- Parallel workers -----------------------------------------------------------------
# One worker process per core (one core is left free). Set N_WORKERS <- 1 to run sequentially.
CLUSTER <- NULL
if (N_WORKERS > 1) {
    CLUSTER <- parallel::makeCluster(N_WORKERS)
    # workers get the packages and every function/constant defined above (incl. sourced files)
    parallel::clusterEvalQ(CLUSTER, {
        library(cellWise)
        library(mlbench)
    })
    parallel::clusterExport(
        CLUSTER,
        setdiff(ls(globalenv()), c("progress", "CLUSTER")),
        envir = globalenv()
    )
}

cat(sprintf(
    "Starting: %d experiments, %d replications still to run, %d worker(s)\n",
    length(EXPERIMENTS),
    progress$total,
    N_WORKERS
))
for (name in names(EXPERIMENTS)) {
    run_experiment(name, EXPERIMENTS[[name]])
}
if (!is.null(CLUSTER)) {
    parallel::stopCluster(CLUSTER)
}
cat(sprintf(
    "\nAll done in %s\n",
    format_duration(as.numeric(difftime(
        Sys.time(),
        progress$start,
        units = "secs"
    )))
))
