{r, fig.width=8, fig.height=8, fig.align='center'}
# 1. Setup Data Generation (x1 and x2 independent)
set.seed(42)
n <- 100
x1 <- runif(n, -10, 10)
x2 <- rnorm(n, mean = 0, sd = 1) # Independent covariate

# Response with non-linear (quadratic) dependence on x1
y <- 0.5 * x1^2 + 0.8 * x2 + rnorm(n, mean = 0, sd = 3)

e12 <- get_ols_res(x1, x2)
ey2 <- get_ols_res(y, x2)

# Fix uniform scale across all 4 subplots
x_lim <- range(e12, na.rm = TRUE)
y_lim <- range(ey2, na.rm = TRUE)

# 3. Setup Graphics Canvas (2x2 Grid with Square Aspect Ratio)
old_par <- par(no.readonly = TRUE)
on.exit(par(old_par))
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1), pty = "s")

# Helper Function for Square Subplots with math notation
plot_k_grid <- function(u, v, k, x_lim, y_lim, main_title) {
  plot(u, v, pch = 16, col = "gray20",
       main = main_title,
       xlab = expression(r[1*"|"*2]), ylab = expression(r[y*"|"*2]),
       xlim = x_lim, ylim = y_lim)
  
  if (!missing(k)) {
    u_cuts <- seq(x_lim[1], x_lim[2], length.out = k + 1)
    v_cuts <- seq(y_lim[1], y_lim[2], length.out = k + 1)
    abline(v = u_cuts, col = "gray50", lty = 2)
    abline(h = v_cuts, col = "gray50", lty = 2)
  }
}

# --- Subplot 1: Unbinned Partial Residuals ---
plot_k_grid(e12, ey2, x_lim = x_lim, y_lim = y_lim,
            main_title = expression(paste("Residuals (", r[y*"|"*2], " vs ", r[1*"|"*2], ")")))

# --- Subplots 2, 3, 4: Gridded Contingency Plots (k = 2, 5, 10) ---
plot_k_grid(e12, ey2, k = 2, x_lim = x_lim, y_lim = y_lim,
            main_title = expression(paste("Grid size ", 2 %*% 2)))

plot_k_grid(e12, ey2, k = 5, x_lim = x_lim, y_lim = y_lim,
            main_title = expression(paste("Grid size ", 5 %*% 5)))

plot_k_grid(e12, ey2, k = 10, x_lim = x_lim, y_lim = y_lim,
            main_title = expression(paste("Grid size ", 10 %*% 10)))

dev.copy(png, filename = "residuals_grids.png", width = 8, height = 8, units = "in", res = 300)
dev.off()