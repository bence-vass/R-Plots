library(ggplot2)
library(patchwork)
library(latex2exp)

#' Plot Scatterplot with OLS Regression Line
#'
#' @param x Numeric vector for predictor variable.
#' @param y Numeric vector for target variable.
#' @param xlab LaTeX string or plain text label for x-axis. Default "$X$".
#' @param ylab LaTeX string or plain text label for y-axis. Default "$Y$".
#' @param title Plot main title. Default "Scatter Plot with OLS Line".
#' @param c Line color for the OLS fit line. Default "red".
#' @param pos Numeric vector of length 2 or 3. If length 2 `c(x, y1)`, y2 is auto-spaced.
#' @param xlim Explicit numeric vector `c(min, max)` for x-axis limits.
#' @param ylim Explicit numeric vector `c(min, max)` for y-axis limits.
#' @return A ggplot object.
#' ==========================================================================================================
plot_scatter_lm <- function(x, y, xlab = "$X$", ylab = "$Y$", 
                            title = "Scatter Plot with OLS Line", 
                            c = "red", pos = NULL, 
                            xlim = NULL, ylim = NULL) {
  
  # Clean data frame
  df <- data.frame(x = as.vector(x), y = as.vector(y))
  
  # Fit Ordinary Least Squares (OLS) model and extract coefficients
  fit <- lm(y ~ x, data = df)
  intercept <- unname(coef(fit)[1])
  slope     <- unname(coef(fit)[2])
  
  # Format coefficients with explicit signs and decimal precision
  intercept_str <- sprintf("%+.3f", intercept)
  slope_str     <- sprintf("%+.3f", slope)
  
  # Render TeX expressions
  b0_label <- TeX(sprintf("$\\beta_0 = %s$", intercept_str))
  b1_label <- TeX(sprintf("$\\beta_1 = %s$", slope_str))
  
  # Determine effective ranges for relative placement (prefer explicit limits if given)
  x_range <- if (!is.null(xlim)) xlim else range(df$x, na.rm = TRUE)
  y_range <- if (!is.null(ylim)) ylim else range(df$y, na.rm = TRUE)
  
  x_span <- x_range[2] - x_range[1]
  y_span <- y_range[2] - y_range[1]
  
  # Handle label positions relative to total canvas height
  if (is.null(pos)) {
    x_pos  <- x_range[1] + 0.03 * x_span
    y_pos1 <- y_range[2] - 0.03 * y_span
    y_pos2 <- y_pos1 - 0.08 * y_span
  } else if (length(pos) == 3) {
    x_pos  <- pos[1]
    y_pos1 <- pos[2]
    y_pos2 <- pos[3] 
  } else {
    x_pos  <- pos[1]
    y_pos1 <- pos[2]
    y_pos2 <- y_pos1 - 0.08 * y_span
  }
  
  # Construct base scatterplot
  p <- ggplot(df, aes(x = x, y = y)) +
    geom_point(color = "black", alpha = 1.0) +
    
    # geom_abline spans the line across the entire panel
    geom_abline(
      intercept = intercept,
      slope     = slope,
      color     = c,
      alpha     = 0.7,
      linetype  = "dashed",
      linewidth = 1
    ) +
    
    # Beta_0 (Top Annotation)
    annotate("text", x = x_pos, y = y_pos1, label = b0_label, 
             hjust = 0, vjust = 1, color = c, size = 4) +
    
    # Beta_1 (Bottom Annotation)
    annotate("text", x = x_pos, y = y_pos2, label = b1_label, 
             hjust = 0, vjust = 1, color = c, size = 4) +
    
    labs(
      title = title, 
      x     = TeX(xlab), 
      y     = TeX(ylab)
    ) +
    theme_minimal()
  
  # Apply limits directly if provided
  if (!is.null(xlim) || !is.null(ylim)) {
    p <- p + coord_cartesian(xlim = xlim, ylim = ylim)
  }
  
  return(p)
}