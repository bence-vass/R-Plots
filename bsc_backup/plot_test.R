library(tikzDevice)

options(
  tikzLatexPackages = c(
    getOption("tikzLatexPackages"),
    "\\usepackage{amsmath}",
    "\\usepackage{amssymb}"
  )
)

tikz("span_plot.tex", standAlone = TRUE, width = 5, height = 4)

x <- seq(-3, 3, length.out = 100)
plot(
  x, x,
  type = "l",
  lwd = 2,
  col = "#1f77b4",
  xlab = "$x_1$",
  ylab = "$x_2$",
  xlim = c(-3, 3),
  ylim = c(-3, 3),
  asp = 1
)
grid()

arrows(0, 0, 1, 1, lwd = 2.5, col = "#d62728", length = 0.1)

legend(
  "topleft",
  legend = c(
    "$\\bigcap \\mathcal{S}_{\\text{drs}} = \\mathcal{S}(\\mathbf{A}) = \\operatorname{span}\\left\\{\\begin{pmatrix} 1 \\\\ 1 \\end{pmatrix}\\right\\}$",
    "$\\mathbf{v} = \\begin{pmatrix} 1 \\\\ 1 \\end{pmatrix}$"
  ),
  col = c("#1f77b4", "#d62728"),
  lwd = c(2, 2.5),
  bty = "n",
  y.intersp = 1.8
)

dev.off()

# Compile to PDF (uses TinyTeX's pdflatex automatically)
pdftools::pdf_convert("span_plot.pdf", format = "png", dpi = 300)

