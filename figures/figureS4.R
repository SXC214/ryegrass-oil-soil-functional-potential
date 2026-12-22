# Figure S4. Adapted from the archived Figure 5 in figures_extension.R.
# From the repository root run Rscript figures/supplement_data.R first, then
# Rscript figures/figureS4.R. An optional argument replaces the generated/ folder.
# Points are arithmetic contrasts. Ranges cover the 36 leave-one-pot-out values.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script, winslash = "/")))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else file.path(root, "generated")
input <- file.path(out, "supplement", "FigureS4.tsv")
if (!file.exists(input)) stop("Run Rscript figures/supplement_data.R from the repository root first.")
d <- read.delim(input, encoding = "UTF-8")
d <- d[order(d$panel, d$display_row), ]
sizes <- c(5L, 5L, 5L, 5L, 2L, 1L)
stopifnot(
  identical(d$panel, rep(LETTERS[1:6], sizes)),
  identical(d$display_row, sequence(sizes)),
  identical(d$KO, rep(c("K05550", "K01856", "K03464", "K01055", "K00496", "K05550"), sizes)),
  identical(d$contrast_id, rep(c("M_HB150_vs_none", "PT_PHB500", "D_D60_P1_HB350_vs_HB150"), c(20, 2, 1))),
  !anyDuplicated(d[c("panel", "source_id")]),
  all(d$n_omissions == 36L), all(is.finite(c(d$delta_CPM, d$deletion_min, d$deletion_max))),
  all(d$deletion_min <= d$delta_CPM & d$delta_CPM <= d$deletion_max)
)

shared <- file.path(root, "sources", "supplementary_data")
key <- read.delim(file.path(shared, "FigS5_source_colors.tsv"), encoding = "UTF-8")
palette_source <- setNames(key$hex, key$source_id)
label_source <- setNames(key$display_label, key$source_id)
stopifnot(all(label_source[d$source_id] == d$source))
source(file.path(shared, "validate_categorical_palette.R"), local = TRUE)
invisible(validate_categorical_palette(palette_source, reuse_policy = "forbid",
                                      scope = "Figure S4", categories = d$source_id))

theme_set(theme_minimal(base_size = 10, base_family = "sans") +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 12),
        strip.text = element_text(face = "bold", size = 10), legend.position = "bottom",
        axis.title = element_text(size = 10), plot.margin = margin(8, 10, 8, 8)))
source_forest <- function(data, title, xlim = NULL) {
  data$row <- factor(data$source_id, levels = rev(data$source_id))
  p <- ggplot(data, aes(delta_CPM, row, color = source_id)) +
    geom_vline(xintercept = 0, color = "#B0B0B0", linetype = 2, linewidth = .4) +
    geom_errorbar(aes(xmin = deletion_min, xmax = deletion_max),
                  orientation = "y", width = .18, linewidth = .8) +
    geom_point(size = 2.9) +
    scale_color_manual(values = palette_source) +
    scale_y_discrete(labels = function(z) vapply(label_source[z], function(s)
      paste(strwrap(s, 28), collapse = "\n"), "")) +
    labs(x = "Arithmetic contrast in contribution CPM", y = NULL, title = title) +
    theme(legend.position = "none", panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 9))
  if (!is.null(xlim)) p <- p + coord_cartesian(xlim = xlim)
  p
}

main <- d[d$panel %in% LETTERS[1:4], ]
limits <- c(floor(min(main$deletion_min, 0) / 10), ceiling(max(main$deletion_max, 0) / 10)) * 10
panels <- lapply(LETTERS[1:4], function(k) {
  data <- main[main$panel == k, ]
  source_forest(data, paste0(k, "  ", data$gene_label[1], " | HB150 vs None, M"), limits)
})
pe <- source_forest(d[d$panel == "E", ], "E  alkB | PHB500, PT")
pf <- source_forest(d[d$panel == "F", ], "F  benB/xylY | planted, day 60\nHB350 - HB150, D")
figure <- (panels[[1]] | panels[[2]]) / (panels[[3]] | panels[[4]]) / (pe | pf) +
  plot_layout(heights = c(1, 1, .65))
dest <- file.path(out, "figures")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(dest, "FigureS4.pdf"), figure, width = 13.5, height = 11.2,
       device = grDevices::cairo_pdf, bg = "white")
ggsave(file.path(dest, "FigureS4.png"), figure, width = 13.5, height = 11.2,
       dpi = 600, device = ragg::agg_png, bg = "white")
