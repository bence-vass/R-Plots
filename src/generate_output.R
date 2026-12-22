# Run from the repository root: Rscript src/generate_output.R
# Runs every script that writes images or text into src/out/.

dir.create("src/out", recursive = TRUE, showWarnings = FALSE)

scripts <- c(
    # "src/simple_3d_plot.R",
    "src/sdr/gridded_chi_example.R",
    "src/sdr/sdr_3plot.R",
    "src/sdr/sdr_vs_var_sel.R",
    "src/sdr/p_values_example.R",
    "src/robust/contamination.R",
    "src/robust/ddc_ols_outliers.R",
    "src/robust/ddc_plot.R",
    "src/robust/ddc_resid_plot.R",
    "src/robust/ols_outliers.R"
)

failed <- character()
for (script in scripts) {
    message("== Running ", script)
    ok <- tryCatch(
        {
            source(script, local = new.env(parent = globalenv()))
            TRUE
        },
        error = function(e) {
            message("FAILED: ", script, ": ", conditionMessage(e))
            FALSE
        }
    )
    while (sink.number() > 0) {
        sink()
    }
    if (!ok) failed <- c(failed, script)
}

if (length(failed) > 0) {
    stop("Scripts failed: ", paste(failed, collapse = ", "), call. = FALSE)
}
message("All outputs written to src/out/")
