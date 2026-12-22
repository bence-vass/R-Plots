library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
source("src/theme.R")

# Figures and summary tables for the simulation chapter (see src/simulation/chapter.md).
# Reads the results written by src/simulation/experiments/run_experiments.R.
# Run from the repository root: Rscript src/simulation/plots/plot_results.R
#
# Output:
#   src/simulation/v2/figures/fig*.png        figures for the thesis
#   src/simulation/v2/figures/summary_*.csv   per-scenario means and standard errors
#   src/simulation/v2/figures/paired_tests.csv robust minus non-robust, per scenario (with fig8)

RESULTS_DIR <- "src/simulation/v2"
FIGURE_DIR <- file.path(RESULTS_DIR, "figures")
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

# Settings that define a scenario (identical to BASE in run_experiments.R)
SETTINGS <- c(
    "n",
    "extra_noise",
    "noise_sd",
    "epsilon",
    "shift",
    "sigma",
    "placement",
    "contaminate_y",
    "paradigm"
)

PIPELINE_LABELS <- c(
    oracle = "Clean data (oracle)",
    nonrobust = "Corrupted data (non-robust)",
    robust = "DDC + gridded Chi-Squared (robust)"
)
PIPELINE_COLORS <- setNames(
    c("#000000", plot_colors$outlier, plot_colors$data_points),
    PIPELINE_LABELS
)

# ---- Step 1: read the results ----------------------------------------------------------
read_experiment <- function(name) {
    read.csv(
        file.path(RESULTS_DIR, paste0(name, ".csv")),
        stringsAsFactors = FALSE
    ) %>%
        mutate(
            pipeline = factor(
                pipeline,
                levels = names(PIPELINE_LABELS),
                labels = PIPELINE_LABELS
            )
        )
}

# ---- Step 2: mean and standard error over the replications ----------------------------
summarise_pipelines <- function(data) {
    data %>%
        group_by(across(all_of(SETTINGS)), n_variables, pipeline) %>%
        summarise(
            replications = dplyr::n(),
            across(
                c(exact_recovery, f1, tpr, fpr),
                list(mean = mean, se = ~ sd(.x) / sqrt(length(.x))),
                .names = "{.col}_{.fn}"
            ),
            across(
                c(
                    ddc_precision,
                    ddc_recall,
                    imputation_mse,
                    contaminated_rows,
                    runtime
                ),
                ~ mean(.x, na.rm = TRUE),
                .names = "{.col}_mean"
            ),
            .groups = "drop"
        )
}

# ---- Step 3: plot building blocks -----------------------------------------------------
#' Text with the settings that are the same in every scenario of the plotted data
#' (sample size, noise, contamination rate, outlier shift and spread, ...), so that each
#' figure states the parameters it was made with.
#'
#' @param summary Summary table of one experiment (from [summarise_pipelines()]).
#' @param extra Optional extra text appended to the caption.
settings_caption <- function(summary, extra = NULL) {
    labels <- c(
        n = "n",
        extra_noise = "extra noise variables",
        noise_sd = "noise sd of y",
        epsilon = "contamination rate epsilon",
        shift = "outlier shift (sd)",
        sigma = "outlier sigma (sd)",
        placement = "contaminated variables",
        contaminate_y = "y contaminated",
        paradigm = "paradigm"
    )
    is_constant <- function(column) length(unique(summary[[column]])) == 1
    fixed <- SETTINGS[vapply(SETTINGS, is_constant, logical(1))]
    parts <- paste0(
        labels[fixed],
        " = ",
        vapply(fixed, function(s) as.character(summary[[s]][1]), character(1))
    )
    if (is_constant("n_variables")) {
        parts <- c(parts, paste0("p = ", summary$n_variables[1]))
    }
    parts <- c(
        parts,
        paste0(summary$replications[1], " replications per point")
    )
    caption <- paste0("Fixed settings: ", paste(parts, collapse = ", "), ".")
    if (!is.null(extra)) {
        caption <- paste(caption, extra)
    }
    paste(strwrap(caption, width = 110), collapse = "\n")
}

save_figure <- function(
    plot,
    name,
    width = 2400,
    height = 1500,
    caption = NULL
) {
    if (!is.null(caption)) {
        caption_theme <- theme(
            plot.caption = element_text(size = 8, hjust = 0, colour = "#444444")
        )
        plot <- if (inherits(plot, "patchwork")) {
            plot + plot_annotation(caption = caption, theme = caption_theme)
        } else {
            plot + labs(caption = caption) + caption_theme
        }
    }
    file <- file.path(FIGURE_DIR, name)
    ggsave(
        file,
        plot,
        width = width,
        height = height,
        units = "px",
        dpi = 300,
        bg = "white"
    )
    message("Saved ", file)
}

#' One metric (mean +- 1 standard error) of the three pipelines against a setting.
plot_pipeline_lines <- function(summary, x, metric, xlab, ylab) {
    mean_col <- paste0(metric, "_mean")
    se_col <- paste0(metric, "_se")

    ggplot(
        summary,
        aes(
            x = .data[[x]],
            y = .data[[mean_col]],
            colour = pipeline,
            group = pipeline
        )
    ) +
        geom_errorbar(
            aes(
                ymin = .data[[mean_col]] - .data[[se_col]],
                ymax = .data[[mean_col]] + .data[[se_col]]
            ),
            width = 0
        ) +
        geom_line(linewidth = 0.9) +
        geom_point(size = 2.2) +
        scale_colour_manual(values = PIPELINE_COLORS) +
        coord_cartesian(ylim = c(0, 1)) +
        labs(x = xlab, y = ylab, colour = NULL) +
        publication_theme() +
        theme(legend.position = "bottom")
}

#' Exact recovery and F1 side by side with one shared legend.
plot_recovery_and_f1 <- function(summary, x, xlab) {
    plot_pipeline_lines(
        summary,
        x,
        "exact_recovery",
        xlab,
        "Exact recovery rate"
    ) +
        plot_pipeline_lines(summary, x, "f1", xlab, "F1 score") +
        plot_layout(guides = "collect") &
        theme(legend.position = "bottom")
}

#' DDC detection quality (precision and recall of the flagged cells) against a setting.
plot_ddc_quality <- function(summary, x, xlab) {
    summary %>%
        filter(pipeline == PIPELINE_LABELS[["robust"]]) %>%
        select(all_of(x), ddc_precision_mean, ddc_recall_mean) %>%
        pivot_longer(
            c(ddc_precision_mean, ddc_recall_mean),
            names_to = "measure",
            values_to = "value"
        ) %>%
        mutate(
            measure = recode(
                measure,
                ddc_precision_mean = "Precision",
                ddc_recall_mean = "Recall"
            )
        ) %>%
        ggplot(aes(
            x = .data[[x]],
            y = value,
            linetype = measure,
            shape = measure
        )) +
        geom_line(linewidth = 0.9, colour = plot_colors$data_points) +
        geom_point(size = 2.2, colour = plot_colors$data_points) +
        coord_cartesian(ylim = c(0, 1)) +
        labs(
            x = xlab,
            y = "DDC cell detection",
            linetype = NULL,
            shape = NULL
        ) +
        publication_theme() +
        theme(legend.position = "bottom")
}

# ---- Step 4: the experiments -------------------------------------------------------------
experiment_names <- c(
    "exp1_contamination_level",
    "exp2_outlier_size",
    "exp3_sample_size_dimension",
    "exp4_response_noise",
    "exp5_contamination_placement",
    "exp6_contaminated_response",
    "exp7_cellwise_vs_casewise",
    # follow-up experiments; used only when they have been run
    "exp2b_outlier_size_fine",
    "exp1b_contamination_level_shift5"
)
experiment_names <- experiment_names[
    file.exists(file.path(RESULTS_DIR, paste0(experiment_names, ".csv")))
]
results <- lapply(setNames(experiment_names, experiment_names), read_experiment)
summaries <- lapply(results, summarise_pipelines)

for (name in experiment_names) {
    write.csv(
        summaries[[name]],
        file.path(FIGURE_DIR, paste0("summary_", name, ".csv")),
        row.names = FALSE
    )
}

# Figure 1: breakdown with the contamination level (experiment 1)
fig1 <- plot_recovery_and_f1(
    summaries$exp1_contamination_level,
    "epsilon",
    expression("Cell contamination probability " * epsilon)
)
save_figure(
    fig1,
    "fig1_contamination_level.png",
    caption = settings_caption(summaries$exp1_contamination_level)
)

# Figure 2: effect of the outlier distance and why DDC helps (experiment 2)
exp2 <- summaries$exp2_outlier_size
fig2 <- plot_pipeline_lines(
    exp2,
    "shift",
    "f1",
    "Outlier distance from the column mean (standard deviations)",
    "F1 score"
) +
    plot_ddc_quality(
        exp2,
        "shift",
        "Outlier distance from the column mean (standard deviations)"
    ) +
    plot_layout(widths = c(1.2, 1))
save_figure(
    fig2,
    "fig2_outlier_size.png",
    width = 3000,
    caption = settings_caption(exp2)
)

# Figure 3: sample size and number of variables (experiment 3)
exp3 <- summaries$exp3_sample_size_dimension %>%
    mutate(p_label = paste0("p = ", n_variables))
fig3 <- plot_pipeline_lines(
    exp3,
    "n",
    "exact_recovery",
    "Sample size n",
    "Exact recovery rate"
) +
    scale_x_log10(breaks = sort(unique(exp3$n))) +
    facet_wrap(~p_label) +
    theme(strip.text = element_text(face = "bold"))
save_figure(
    fig3,
    "fig3_sample_size_dimension.png",
    width = 2800,
    caption = settings_caption(exp3)
)

# Figure 4: noise level of the response (experiment 4)
fig4 <- plot_recovery_and_f1(
    summaries$exp4_response_noise,
    "noise_sd",
    "Noise standard deviation of y"
)
save_figure(
    fig4,
    "fig4_response_noise.png",
    caption = settings_caption(summaries$exp4_response_noise)
)

# Figure 5: where and how the contamination happens (experiments 5, 6 and 7)
factor_levels <- bind_rows(
    summaries$exp5_contamination_placement %>%
        mutate(
            factor = "Contaminated variables",
            level = recode(
                placement,
                all = "all",
                informative = "x1-x5 only",
                noise = "noise only"
            )
        ),
    summaries$exp6_contaminated_response %>%
        mutate(
            factor = "Response y",
            level = ifelse(contaminate_y, "contaminated", "clean")
        ),
    summaries$exp7_cellwise_vs_casewise %>%
        mutate(factor = "Paradigm (epsilon = 0.05)", level = paradigm)
)
fig5 <- ggplot(
    factor_levels,
    aes(x = level, y = f1_mean, fill = pipeline)
) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_errorbar(
        aes(ymin = f1_mean - f1_se, ymax = f1_mean + f1_se),
        position = position_dodge(width = 0.8),
        width = 0.2
    ) +
    facet_wrap(~factor, scales = "free_x") +
    scale_fill_manual(values = PIPELINE_COLORS) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = "F1 score", fill = NULL) +
    publication_theme() +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold"))
save_figure(
    fig5,
    "fig5_contamination_placement_response_paradigm.png",
    width = 3200,
    caption = settings_caption(
        summaries$exp5_contamination_placement,
        "The paradigm panel (experiment 7) uses epsilon = 0.05; the response panel (experiment 6) contaminates y as indicated."
    )
)

# Figure 6: how often each variable is selected (epsilon = 0.05 of experiment 1)
variable_names <- paste0("x", 1:10)
selection_frequency <- results$exp1_contamination_level %>%
    filter(epsilon == 0.05) %>%
    group_by(pipeline) %>%
    group_modify(function(rows, key) {
        selected_sets <- strsplit(rows$selected, " ", fixed = TRUE)
        tibble(
            variable = factor(variable_names, levels = variable_names),
            frequency = vapply(
                variable_names,
                function(v) {
                    mean(vapply(
                        selected_sets,
                        function(s) v %in% s,
                        logical(1)
                    ))
                },
                numeric(1)
            )
        )
    })
fig6 <- ggplot(
    selection_frequency,
    aes(x = variable, y = pipeline, fill = frequency)
) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.0f%%", 100 * frequency)), size = 3) +
    scale_fill_gradient(
        low = "white",
        high = plot_colors$data_points,
        limits = c(0, 1)
    ) +
    labs(
        x = "Variable (x1-x5 informative)",
        y = NULL,
        fill = "Selection\nfrequency"
    ) +
    publication_theme() +
    theme(panel.grid = element_blank())
save_figure(
    fig6,
    "fig6_selection_frequency.png",
    width = 2800,
    height = 1100,
    caption = settings_caption(
        summaries$exp1_contamination_level,
        "Shown for epsilon = 0.05."
    )
)

# Figure 7: DDC detection quality against the contamination level (experiment 1)
fig7 <- plot_ddc_quality(
    summaries$exp1_contamination_level,
    "epsilon",
    expression("Cell contamination probability " * epsilon)
)
save_figure(
    fig7,
    "fig7_ddc_quality_vs_epsilon.png",
    width = 2000,
    caption = settings_caption(summaries$exp1_contamination_level)
)

# Figure 9: fine grid of the outlier distance, where DDC starts to detect (experiment 2b)
if ("exp2b_outlier_size_fine" %in% experiment_names) {
    exp2b <- summaries$exp2b_outlier_size_fine
    shift_label <- "Outlier distance from the column mean (standard deviations)"
    fig9 <- plot_pipeline_lines(exp2b, "shift", "f1", shift_label, "F1 score") +
        plot_ddc_quality(exp2b, "shift", shift_label) +
        plot_layout(widths = c(1.2, 1))
    save_figure(
        fig9,
        "fig9_outlier_size_fine.png",
        width = 3000,
        caption = settings_caption(exp2b)
    )
}

# Figures 10 and 11: contamination level with outliers at 5 standard deviations (experiment 1b)
if ("exp1b_contamination_level_shift5" %in% experiment_names) {
    exp1b <- summaries$exp1b_contamination_level_shift5
    epsilon_label <- expression("Cell contamination probability " * epsilon)
    fig10 <- plot_recovery_and_f1(exp1b, "epsilon", epsilon_label)
    save_figure(
        fig10,
        "fig10_contamination_level_shift5.png",
        caption = settings_caption(exp1b)
    )

    fig11 <- plot_ddc_quality(exp1b, "epsilon", epsilon_label)
    save_figure(
        fig11,
        "fig11_ddc_quality_vs_epsilon_shift5.png",
        width = 2000,
        caption = settings_caption(exp1b)
    )
}

# ---- Step 5: paired comparison robust versus non-robust ----------------------------------
# Both pipelines use the same data in each replication, so the difference is computed per
# replication. t = mean difference / standard error (|t| > 2 is roughly significant at 5%;
# no correction for the number of scenarios).
robust_label <- PIPELINE_LABELS[["robust"]]
nonrobust_label <- PIPELINE_LABELS[["nonrobust"]]
varied_settings <- list(
    exp1_contamination_level = "epsilon",
    exp2_outlier_size = "shift",
    exp3_sample_size_dimension = c("n", "extra_noise"),
    exp4_response_noise = "noise_sd",
    exp5_contamination_placement = "placement",
    exp6_contaminated_response = "contaminate_y",
    exp7_cellwise_vs_casewise = "paradigm",
    exp2b_outlier_size_fine = "shift",
    exp1b_contamination_level_shift5 = "epsilon"
)

paired_tests <- bind_rows(lapply(experiment_names, function(name) {
    per_replication <- results[[name]] %>%
        filter(pipeline != PIPELINE_LABELS[["oracle"]]) %>%
        group_by(across(all_of(SETTINGS)), replication) %>%
        summarise(
            diff_f1 = f1[pipeline == robust_label] -
                f1[pipeline == nonrobust_label],
            diff_exact = exact_recovery[pipeline == robust_label] -
                exact_recovery[pipeline == nonrobust_label],
            .groups = "drop"
        )

    per_replication %>%
        group_by(across(all_of(SETTINGS))) %>%
        summarise(
            mean_diff_f1 = mean(diff_f1),
            se_diff_f1 = sd(diff_f1) / sqrt(dplyr::n()),
            robust_better = sum(diff_exact > 0),
            robust_worse = sum(diff_exact < 0),
            replications = dplyr::n(),
            .groups = "drop"
        ) %>%
        mutate(
            experiment = name,
            t_statistic = mean_diff_f1 / se_diff_f1,
            scenario = apply(
                across(all_of(varied_settings[[name]])),
                1,
                function(row) {
                    paste(
                        varied_settings[[name]],
                        trimws(row),
                        sep = " = ",
                        collapse = ", "
                    )
                }
            )
        )
}))
write.csv(
    paired_tests,
    file.path(FIGURE_DIR, "paired_tests.csv"),
    row.names = FALSE
)

# Figure 8: gain in F1 from cleaning (robust minus non-robust), mean and 95% interval
paired_plot_data <- paired_tests %>%
    mutate(label = paste0(sub("_.*", "", experiment), ": ", scenario))
paired_plot_data$label <- factor(
    paired_plot_data$label,
    levels = rev(unique(paired_plot_data$label))
)
fig8 <- ggplot(paired_plot_data, aes(x = mean_diff_f1, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#555555") +
    geom_errorbar(
        aes(
            xmin = mean_diff_f1 - 1.96 * se_diff_f1,
            xmax = mean_diff_f1 + 1.96 * se_diff_f1
        ),
        orientation = "y",
        width = 0.3,
        colour = plot_colors$data_points
    ) +
    geom_point(size = 2, colour = plot_colors$data_points) +
    labs(
        x = "Gain in F1 from DDC cleaning (robust minus non-robust)",
        y = NULL
    ) +
    publication_theme() +
    theme(axis.text.y = element_text(size = rel(0.8)))
save_figure(
    fig8,
    "fig8_paired_f1_gain.png",
    width = 2400,
    height = 3200,
    caption = paste(
        "Each row is one scenario (experiment: varied setting); all other settings as in the",
        "experiment. 200 replications per scenario, bars are 95% intervals of the mean paired difference."
    )
)

# ---- Step 6: quality of the selected variable sets ----------------------------------------
# Beyond F1: are all truly relevant variables (x1-x5) found, how many noise variables are
# selected, and how often is each single variable selected.
N_TRUE <- 5

set_quality <- function(data, by) {
    data %>%
        group_by(across(all_of(c(by, "pipeline")))) %>%
        summarise(
            all_relevant_found = mean(tp == N_TRUE),
            no_false_positive = mean(fp == 0),
            exact_recovery = mean(exact_recovery),
            mean_false_positives = mean(fp),
            mean_missed = mean(fn),
            mean_selected = mean(tp + fp),
            .groups = "drop"
        )
}

selection_frequencies <- function(data, by) {
    data %>%
        group_by(across(all_of(c(by, "pipeline")))) %>%
        group_modify(function(rows, key) {
            selected_sets <- strsplit(rows$selected, " ", fixed = TRUE)
            vars <- paste0("x", seq_len(rows$n_variables[1]))
            tibble(
                variable = factor(vars, levels = vars),
                frequency = vapply(
                    vars,
                    function(v) {
                        mean(vapply(
                            selected_sets,
                            function(s) v %in% s,
                            logical(1)
                        ))
                    },
                    numeric(1)
                )
            )
        }) %>%
        ungroup()
}

quality <- lapply(setNames(experiment_names, experiment_names), function(name) {
    set_quality(results[[name]], varied_settings[[name]])
})
frequencies <- lapply(
    setNames(experiment_names, experiment_names),
    function(name) {
        selection_frequencies(results[[name]], varied_settings[[name]])
    }
)
for (name in experiment_names) {
    write.csv(
        quality[[name]],
        file.path(FIGURE_DIR, paste0("quality_", name, ".csv")),
        row.names = FALSE
    )
    write.csv(
        frequencies[[name]],
        file.path(FIGURE_DIR, paste0("frequency_", name, ".csv")),
        row.names = FALSE
    )
}

#' Three panels against a setting: share of replications in which all relevant variables
#' are found, mean number of false positives, and mean number of selected variables.
plot_set_quality <- function(quality, x, xlab) {
    line_panel <- function(metric, ylab, ylim = NULL, reference = NULL) {
        p <- ggplot(
            quality,
            aes(
                x = .data[[x]],
                y = .data[[metric]],
                colour = pipeline,
                group = pipeline
            )
        ) +
            geom_line(linewidth = 0.9) +
            geom_point(size = 2.2) +
            scale_colour_manual(values = PIPELINE_COLORS) +
            labs(x = xlab, y = ylab, colour = NULL) +
            publication_theme() +
            theme(legend.position = "bottom")
        if (!is.null(reference)) {
            p <- p +
                geom_hline(
                    yintercept = reference,
                    linetype = "dashed",
                    colour = "#555555"
                )
        }
        if (!is.null(ylim)) {
            p <- p + coord_cartesian(ylim = ylim)
        }
        p
    }
    line_panel(
        "all_relevant_found",
        "All 5 relevant variables found",
        c(0, 1)
    ) +
        line_panel("mean_false_positives", "Mean number of false positives") +
        line_panel(
            "mean_selected",
            "Mean number of selected variables",
            reference = N_TRUE
        ) +
        plot_layout(guides = "collect") &
        theme(legend.position = "bottom")
}

# Figure 12: selected variable sets against the contamination level, shift = 5 (experiment 1b)
# Figure 13: selected variable sets against the outlier distance (experiment 2b)
# Figure 14: selection frequency of every variable (experiment 1b)
if ("exp1b_contamination_level_shift5" %in% experiment_names) {
    fig12 <- plot_set_quality(
        quality$exp1b_contamination_level_shift5,
        "epsilon",
        expression("Cell contamination probability " * epsilon)
    )
    save_figure(
        fig12,
        "fig12_variable_sets_vs_epsilon_shift5.png",
        width = 3200,
        caption = settings_caption(summaries$exp1b_contamination_level_shift5)
    )

    shown <- c(0.01, 0.05, 0.1, 0.2)
    fig14 <- ggplot(
        frequencies$exp1b_contamination_level_shift5 %>%
            filter(epsilon %in% shown),
        aes(x = variable, y = pipeline, fill = frequency)
    ) +
        geom_tile(colour = "white") +
        geom_text(aes(label = sprintf("%.0f%%", 100 * frequency)), size = 2.8) +
        facet_wrap(~epsilon, ncol = 1, labeller = label_both) +
        scale_fill_gradient(
            low = "white",
            high = plot_colors$data_points,
            limits = c(0, 1)
        ) +
        labs(
            x = "Variable (x1-x5 relevant)",
            y = NULL,
            fill = "Selection\nfrequency"
        ) +
        publication_theme() +
        theme(
            panel.grid = element_blank(),
            strip.text = element_text(face = "bold")
        )
    save_figure(
        fig14,
        "fig14_selection_frequency_shift5.png",
        width = 2800,
        height = 3200,
        caption = settings_caption(summaries$exp1b_contamination_level_shift5)
    )
}
if ("exp2b_outlier_size_fine" %in% experiment_names) {
    fig13 <- plot_set_quality(
        quality$exp2b_outlier_size_fine,
        "shift",
        "Outlier distance from the column mean (standard deviations)"
    )
    save_figure(
        fig13,
        "fig13_variable_sets_vs_shift.png",
        width = 3200,
        caption = settings_caption(summaries$exp2b_outlier_size_fine)
    )
}

message("All figures written to ", FIGURE_DIR)
