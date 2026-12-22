# Adapted from the archived display script. Use the column names in Tables S2 and S3.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
output_dir <- dirname(dirname(normalizePath(script_path, winslash = "/")))
table_names <- file.path("tables", c(
  "TableS2_candidate_mapping.xlsx", "TableS3_all71_functional_results.xlsx"
))
input <- file.path(output_dir, table_names)
stopifnot(all(file.exists(input)))
mapping <- openxlsx::read.xlsx(input[1], sheet = "Pathway_reaction_KO", check.names = FALSE)
results <- openxlsx::read.xlsx(input[2], sheet = "All71_results", check.names = FALSE)
results$robust_significant <- as.logical(results$robust_significant)
results$main_FDR_significant <- as.logical(results$main_FDR_significant)
stopifnot(nrow(results) == (83 + 19) * 71)

pathway_labels <- c(
  "PWY-5415" = "Catechol meta I (PWY-5415)", "PWY-5420" = "Catechol meta II",
  "PWY-5419" = "Catechol to oxopentenoate",
  "CATECHOL-ORTHO-CLEAVAGE-PWY" = "Catechol ortho / beta-ketoadipate",
  "PWY-5417" = "Catechol ortho III", "PROTOCATECHUATE-ORTHO-CLEAVAGE-PWY" = "Protocatechuate ortho",
  "P184-PWY" = "Protocatechuate meta", "PWY0-321" = "Phenylacetate aerobic",
  "P281-PWY" = "3-Phenylpropanoate", "PWY-1361" = "Benzoyl-CoA aerobic",
  "PWY-5178" = "Toluene IV", "PWY-5180" = "Toluene I/II (PWY-5180 / PWY-5182)",
  "PWY-5181" = "Toluene III",
  "PWY-5266" = "p-Cymene / p-cumate (PWY-5266 / PWY-5273)",
  "FAO-PWY" = "Fatty-acid beta-oxidation", "GLYOXYLATE-BYPASS" = "Glyoxylate cycle",
  "TCA" = "TCA cycle"
)
ko_labels <- c(
  K02554 = "mhpD \u00b7 hydratase", K10216 = "dmpD/xylF \u00b7 hydrolase",
  K00496 = "alkB", K05973 = "phaZ", K07518 = "HB-dimer hydrolase",
  K00019 = "bdhA", K01907 = "acsA", K01028 = "scoA", K01029 = "scoB",
  K01034 = "atoD", K01035 = "atoA", K00626 = "atoB", K00023 = "phbB", K03821 = "phaC"
)
time_results <- subset(results, contrast_class == "T")
conditions <- c("none", "HB150", "HB350", "HB550", "PHB500", "PHB1500")
expected_contrasts <- c(paste0("T_P0_", conditions), paste0("T_P1_", conditions))

# Collapse display rows only after matching the two estimated profiles across every contrast.
paired_ids <- list(c("PWY-5180", "PWY-5182"), c("PWY-5266", "PWY-5273"))
checked_cols <- c("contrast_id", "effect", "q", "main_FDR_significant", "robust_significant")
for (pair in paired_ids) {
  left <- results[results$feature == pair[1], checked_cols]
  right <- results[results$feature == pair[2], checked_cols]
  left <- left[order(left$contrast_id), ]
  right <- right[order(right$contrast_id), ]
  rownames(left) <- rownames(right) <- NULL
  stopifnot(nrow(left) == 71L, identical(left, right))
}
stopifnot(length(pathway_labels) == 17L,
          setequal(c(names(pathway_labels), "PWY-5182", "PWY-5273"),
                   unique(results$feature[!grepl("^K[0-9]{5}$", results$feature)])))

for (feature in c(names(pathway_labels), names(ko_labels))) {
  rows <- time_results[time_results$feature == feature, ]
  stopifnot(identical(sort(rows$contrast_id), sort(expected_contrasts)),
            !anyNA(rows[, c("effect", "robust_significant", "main_FDR_significant")]),
            all(rows$main_FDR_significant == (rows$q < 0.05)))
}
new_rows <- subset(time_results, feature %in% c("K02554", "K10216"))
mapped <- subset(mapping, pathway == "PWY-5415")
stopifnot(any(mapped$KO == "K02554" & mapped$EC == "4.2.1.80", na.rm = TRUE),
          any(mapped$KO == "K10216" & mapped$EC == "3.7.1.9", na.rm = TRUE),
          nrow(new_rows) == 24L)
hydratase <- subset(new_rows, feature == "K02554")
hydrolase <- subset(new_rows, feature == "K10216")
stopifnot(all(hydratase$effect > 0 & hydratase$robust_significant),
          all(with(subset(hydrolase, planting == "0"), effect < 0 & robust_significant)),
          !any(subset(hydrolase, planting == "1")$main_FDR_significant))

# Layout and zero-centred asinh colour mapping follow the original Figure 1.
# Reserved rows at the top of each B block are section headings, not missing data.
heat_colours <- c("#6B9ECC", "#F8F8F5", "#E0807A")
# Shape encodes statistical support across both panels. The same black ink is
# legible on the blue, neutral and red backgrounds throughout the effect scale.
marker_colour <- "#000000"
heatmap_panel <- function(labels, display_order, panel_title, limit, group_headings = NULL) {
  data <- time_results[time_results$feature %in% names(labels), ]
  data$row <- match(data$feature, rev(display_order))
  data$col <- match(data$condition, conditions)
  data$plant <- factor(data$planting, levels = c("0", "1"), labels = c("Unplanted", "Planted"))
  data$mark <- ifelse(data$robust_significant, "All checks", "Main FDR only")
  stopifnot(!anyNA(data[, c("row", "col", "plant")]), all(abs(data$effect) <= limit))
  axis_labels <- unname(labels[rev(display_order)])
  axis_labels[is.na(axis_labels)] <- ""
  fill_breaks <- if (limit == 12) c(-12, -6, -3, 0, 3, 6, 12) else c(-3, -1.5, 0, 1.5, 3)
  p <- ggplot(data, aes(col, row)) +
    geom_tile(aes(fill = effect), width = 1, height = 1, colour = "white", linewidth = .35)
  if (!is.null(group_headings)) {
    heading_data <- data.frame(row = match(names(group_headings), rev(display_order)),
                               label = unname(group_headings))
    p <- p +
      geom_rect(data = heading_data, aes(ymin = row - .44, ymax = row + .44),
                xmin = .5, xmax = 6.5, fill = "#F1F4F6", inherit.aes = FALSE) +
      geom_text(data = transform(heading_data, plant = factor("Unplanted", levels = levels(data$plant))),
                aes(y = row, label = label), x = .62, hjust = 0, colour = "#263342",
                fontface = "bold", size = 2.6, inherit.aes = FALSE)
  }
  p +
    geom_point(data = data[data$main_FDR_significant, ], aes(shape = mark),
               colour = marker_colour, size = 1.55, stroke = .52) +
    scale_shape_manual(name = NULL, values = c("All checks" = 16, "Main FDR only" = 1),
                       breaks = c("All checks", "Main FDR only"),
                       guide = guide_legend(order = 2, nrow = 1,
                                            override.aes = list(colour = marker_colour, size = 2))) +
    scale_fill_gradient2(low = heat_colours[1], mid = heat_colours[2], high = heat_colours[3], midpoint = 0,
                         limits = c(-limit, limit), transform = scales::transform_asinh(),
                         breaks = fill_breaks, name = "Time effect (asinh)",
                         guide = guide_colourbar(order = 1, display = "rectangles",
                           barwidth = grid::unit(45, "mm"), barheight = grid::unit(2.5, "mm"))) +
    scale_x_continuous(breaks = 1:6, labels = c("None", conditions[-1]),
                       limits = c(.5, 6.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(display_order), labels = axis_labels,
                       limits = c(.5, length(display_order) + .5), expand = c(0, 0)) +
    facet_grid(~plant) +
    labs(title = panel_title, x = NULL, y = NULL) +
    theme_minimal(base_size = 9, base_family = "sans") +
    theme(panel.grid = element_blank(), plot.title.position = "panel",
          plot.title = element_text(face = "bold", size = 10, hjust = 0),
          strip.text = element_text(face = "bold", size = 9),
          axis.text = element_text(colour = "#263342"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 7.2),
          axis.text.y = element_text(size = 7.6),
          panel.spacing.x = grid::unit(4, "mm"), legend.position = "bottom",
          legend.box = "horizontal", legend.text = element_text(size = 7),
          legend.title = element_text(size = 7),
          plot.margin = margin(6, 5, 4, 5), plot.background = element_rect(fill = "white", colour = NA))
}

ko_order <- c("aromatic", names(ko_labels)[1:2], "other", names(ko_labels)[-(1:2)])
groups <- c(aromatic = "Catechol meta-cleavage (PWY-5415)", other = "Alkane oxidation and HB/PHB metabolism")
panel_a <- heatmap_panel(pathway_labels, names(pathway_labels), "A  Pathways", 12)
panel_b <- heatmap_panel(ko_labels, ko_order, "B  Selected reaction-associated KO families", 3, groups)

plot <- (panel_a / panel_b) + plot_layout(heights = c(17, 16))

output_dir <- file.path(output_dir, "generated")
figure_dir <- file.path(output_dir, "figures")
qa_dir <- file.path(output_dir, "qa")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, "Figure1.png"), plot, device = ragg::agg_png,
       width = 7.2, height = 9, dpi = 600, bg = "white")
ggsave(file.path(figure_dir, "Figure1.pdf"), plot, device = cairo_pdf,
       width = 7.2, height = 9, bg = "white")
ggsave(file.path(qa_dir, "Figure1_preview.png"), plot, device = ragg::agg_png,
       width = 7.2, height = 9, dpi = 150, bg = "white")
