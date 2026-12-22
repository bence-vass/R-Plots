#' Plot Chi-Squared Contingency Grid
#'
#' Renders a visual representation of a contingency grid for categorical,
#' continuous, or mixed input pairs.
#'
#' @param u Vector representing the X-axis variable.
#' @param v Vector representing the Y-axis variable.
#' @param u_bins Factor vector of binned u values.
#' @param v_bins Factor vector of binned v values.
#' @param u_cuts Cut points or factor levels for u.
#' @param v_cuts Cut points or factor levels for v.
#' @param grid_table Contingency table matrix from table(v_bins, u_bins).
#' @param k Number of bins used for numeric discretization.
#' @param is_v_factor Logical indicating if v is categorical/factor.
#' @param is_u_factor Logical indicating if u is categorical/factor.
#' @param plot_title Optional title for the plot; defaults to a description of the grid.
#'
#' ==========================================================================================================
plot_gridded_chi_squared <- function(
    u,
    v,
    u_bins,
    v_bins,
    u_cuts,
    v_cuts,
    grid_table,
    k,
    is_v_factor = FALSE,
    is_u_factor = FALSE,
    plot_title = NULL
) {
    # Save only the parameter changed below, so a caller's multi-panel layout (mfrow) is preserved
    old_par <- par("mar")
    on.exit(par(old_par))

    # CASE 1: Both variables are categorical / factors
    if (is_u_factor && is_v_factor) {
        # Extract row and column labels directly from the contingency table
        u_labels <- colnames(grid_table)
        v_labels <- rownames(grid_table)

        # Expand margins (bottom, left, top, right) to fit long category text
        par(mar = c(9, 9, 4, 2) + 0.1)

        # Initialize an empty canvas with 1-based index boundaries for category levels
        plot(
            NULL,
            NULL,
            xlim = c(0.5, length(u_labels) + 0.5),
            ylim = c(0.5, length(v_labels) + 0.5),
            xaxt = "n",
            yaxt = "n",
            xlab = "Residual U",
            ylab = "Residual V",
            main = if (is.null(plot_title)) {
                "Categorical Contingency Grid"
            } else {
                plot_title
            },
            asp = 1
        ) # Force 1:1 aspect ratio since both axes use discrete integer steps

        # Draw custom categorical axis tick labels
        axis(
            1,
            at = 1:length(u_labels),
            labels = u_labels,
            las = 2,
            cex.axis = 0.8
        ) # Vertical X labels
        axis(
            2,
            at = 1:length(v_labels),
            labels = v_labels,
            las = 1,
            cex.axis = 0.8
        ) # Horizontal Y labels

        # Draw background reference grid lines along category centers
        abline(v = 1:length(u_labels), col = "gray80", lty = 2)
        abline(h = 1:length(v_labels), col = "gray80", lty = 2)

        # Convert contingency matrix to a long data frame containing frequencies and factor levels
        df_counts <- as.data.frame(grid_table)
        x_coords <- as.numeric(df_counts$u_bins)
        y_coords <- as.numeric(df_counts$v_bins)

        # Scale point sizesL returns NA for 0s, guarantees min_size for Freq >= 1
        min_size <- 0.8
        max_size <- 2.5
        sizes <- ifelse(
            df_counts$Freq == 0,
            NA,
            min_size +
                (max_size - min_size) *
                    (sqrt(pmax(0, df_counts$Freq - 1)) /
                        sqrt(pmax(1, max(df_counts$Freq) - 1)))
        )

        # Plot frequency dots at coordinate intersections
        points(x_coords, y_coords, pch = 16, col = "blue", cex = sizes)
    } else {
        # CASE 2 & 3: Mixed (Continuous/Categorical) or purely continuous variables

        # Convert factor vectors to 1-based integer sequences for plotting against continuous data
        plot_u <- if (is_u_factor) as.numeric(as.factor(u)) else u
        plot_v <- if (is_v_factor) as.numeric(as.factor(v)) else v

        # Suppress standard axis ticks if the axis represents a categorical factor
        x_axis_type <- if (is_u_factor) "n" else NULL
        y_axis_type <- if (is_v_factor) "n" else NULL

        # Establish plot bounds (categorical axes get padding; continuous axes use raw range)
        x_limits <- if (is_u_factor) {
            c(0.5, length(u_cuts) + 0.5)
        } else {
            range(plot_u, na.rm = TRUE)
        }
        y_limits <- if (is_v_factor) {
            c(0.5, length(v_cuts) + 0.5)
        } else {
            range(plot_v, na.rm = TRUE)
        }

        # Expand margins if at least one axis contains categorical labels
        if (is_u_factor || is_v_factor) {
            par(mar = c(9, 9, 4, 2) + 0.1)
        }

        # Render raw data scatter plot
        plot(
            plot_u,
            plot_v,
            pch = 16,
            col = "blue",
            main = if (is.null(plot_title)) paste("k =", k) else plot_title,
            xlab = "Residual U",
            ylab = "Residual V",
            xaxt = x_axis_type,
            yaxt = y_axis_type,
            xlim = x_limits,
            ylim = y_limits
        )

        # Format X-Axis (U): Custom discrete ticks for factors, red bin cut lines for continuous
        if (is_u_factor) {
            axis(
                1,
                at = 1:length(u_cuts),
                labels = u_cuts,
                las = 2,
                cex.axis = 0.8
            )
            abline(v = 1:length(u_cuts), col = "gray80", lty = 2)
        } else {
            abline(v = u_cuts, col = "red", lty = 2)
        }

        # Format Y-Axis (V): Custom discrete ticks for factors, red bin cut lines for continuous
        if (is_v_factor) {
            axis(
                2,
                at = 1:length(v_cuts),
                labels = v_cuts,
                las = 1,
                cex.axis = 0.8
            )
            abline(h = 1:length(v_cuts), col = "gray80", lty = 2)
        } else {
            abline(h = v_cuts, col = "red", lty = 2)
        }
    }
}
