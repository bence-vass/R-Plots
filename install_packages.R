packages <- c(
    "ggplot2",
    "patchwork",
    "scales",
    "dplyr",
    "tidyr",
    "cellWise",
    "latex2exp",
    "scatterplot3d",
    "tikzDevice",
    "pdftools",
    "this.path",
    "testthat",
    # VS Code R extension
    "jsonlite",
    "rmarkdown",
    "knitr",
    "mlbench",
    "languageserver"
)

missing_packages <- setdiff(packages, rownames(installed.packages()))

if (length(missing_packages) > 0) {
    install.packages(missing_packages, repos = "https://cloud.r-project.org")
} else {
    message("All packages are already installed.")
}
