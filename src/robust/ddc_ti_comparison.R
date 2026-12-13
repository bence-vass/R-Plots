library(ggplot2)
library(grid)

source("src/theme.R")

set.seed(42)
sample_size <- 10

x1 <- rnorm(sample_size, mean = 0, sd = 1)
x2 <- 0.9 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x3 <- 0.8 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x4 <- 0.7 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
x5 <- 0.6 * x1 + rnorm(sample_size, mean = 0, sd = 0.25)
X_true <- cbind(X1 = x1, X2 = x2, X3 = x3, X4 = x4, X5 = x5)

X_corrupted <- X_true
X_corrupted[2, 4] <- 3.5
X_corrupted[4, 3] <- -3.5
X_corrupted[10, ] <- c(3.8, 4.1, 4.4, 3.6, 4.2)

ddc_res <- cellWise::DDC(X_corrupted, DDCpars = list(silent = TRUE))
Ti_raw <- rowMeans(stats::pchisq(ddc_res$stdResid^2, df = 1), na.rm = TRUE)
# Under normal inliers, pchisq(Z^2, 1) is uniform with mean 0.5; subtracting
# this centers the mean CDF score at zero, matching DDC's raw Ti.
Ti_standardized <- (Ti_raw - 0.5 - ddc_res$medTi) / ddc_res$madTi

Ti_comparison <- data.frame(
    Observation = rep(seq_len(sample_size), times = 3),
    Metric = rep(c("DDC", "Standardized", "Raw CDF"), each = sample_size),
    Score = c(as.numeric(ddc_res$Ti), Ti_standardized, Ti_raw)
)
Ti_comparison$Observation <- factor(
    Ti_comparison$Observation,
    levels = rev(seq_len(sample_size))
)
Ti_comparison$Metric <- factor(
    Ti_comparison$Metric,
    levels = c("DDC", "Standardized", "Raw CDF")
)
Ti_comparison$Magnitude <- abs(Ti_comparison$Score)
score_limit <- max(Ti_comparison$Magnitude)
Ti_comparison$Label_color <- ifelse(
    Ti_comparison$Magnitude / score_limit > 0.55,
    "white",
    "black"
)

ti_plot <- ggplot(
    Ti_comparison,
    aes(x = Metric, y = Observation)
) +
    geom_tile(aes(fill = Magnitude), colour = "gray40", linewidth = 0.4) +
    geom_text(
        aes(label = sprintf("%.1f", Score), colour = Label_color),
        fontface = "bold",
        size = 3.5,
        show.legend = FALSE
    ) +
    scale_fill_gradient(
        low = "white",
        high = "gray20",
        limits = c(0, score_limit),
        name = "|Score|"
    ) +
    scale_colour_identity() +
    scale_x_discrete(expand = expansion(mult = 0)) +
    scale_y_discrete(expand = expansion(mult = 0)) +
    coord_fixed(ratio = 1, expand = FALSE) +
    labs(
        title = expression("DDC and calculated " * T[i] * " scores"),
        subtitle = "DDC, standardized, and raw CDF scores",
        x = NULL,
        y = NULL
    ) +
    publication_theme() +
    theme(
        axis.line = element_blank(),
        panel.grid = element_blank(),
        panel.border = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5),
        axis.ticks = element_line(colour = "black", linewidth = 0.5),
        axis.ticks.length = unit(0.15, "cm")
    )

image_dir <- "src/robust/images"
if (!dir.exists(image_dir)) {
    dir.create(image_dir, recursive = TRUE)
}
output_file <- "src/robust/images/ddc_ti_comparison.png"

ggsave(
    filename = output_file,
    plot = ti_plot,
    width = 4.5,
    height = 10.5,
    units = "in",
    dpi = 300,
    bg = "white"
)
message("Saved PNG to ", output_file)
