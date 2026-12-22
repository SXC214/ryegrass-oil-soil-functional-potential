# Rebuild Figure 5 from the archived cell means, source tables and Table S4.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

root <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=",commandArgs(), value=TRUE)[1]),winslash="/")))
out_dir <- file.path(root, "generated")
files <- c(
  s4 = "tables/TableS4_genus_source_contributions.xlsx",
  pots = "sources/supplementary_data/FigS5_all_lineage_samples.tsv.gz",
  colors = "sources/supplementary_data/FigS5_source_colors.tsv",
  totals = "sources/Source_NSTI/inputs/sample_KO_totals.tsv",
  metadata = "sources/Source_NSTI/inputs/sample_metadata.tsv",
  source_means = "sources/Source_NSTI/inputs/figure5_reference_cell_means.tsv"
)
paths <- setNames(file.path(root,files),names(files))
stopifnot(all(file.exists(paths)))

dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "qa"), recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path) {
  utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA", fileEncoding = "UTF-8")
}
read_s4 <- function(sheet, columns) {
  header <- readxl::read_excel(paths["s4"], sheet = sheet, n_max = 0)
  types <- ifelse(names(header) %in% columns, "guess", "skip")
  as.data.frame(readxl::read_excel(paths["s4"], sheet = sheet, col_types = types, na = c("", "NA")))
}

ko_ids <- c("K05550", "K01856", "K03464", "K01055")
gene_labels <- c("benB/xylY", "catB", "catC", "pcaD")
source_ids <- c("G0667", "G0688", "G0728", "G0059", "G0630", "G0619", "G0687")
colors <- read_tsv(paths["colors"])
pal <- setNames(colors$hex, colors$source_id)
stopifnot(!anyDuplicated(pal), all(c(source_ids, "G0058", "Other") %in% names(pal)))

# Panel A
full_m <- read_s4("HB150_M_4KO_ranked",
                  c("KO", "source_id", "contrast_id", "delta_contribution_CPM",
                    "LOPO_CPM_sign_reversals", "rank_abs_M"))
stopifnot(nrow(full_m) == 3240L, all(table(full_m$KO) == 810L),
          setequal(full_m$KO, ko_ids), all(full_m$contrast_id == "M_HB150_vs_none"),
          setequal(source_ids, full_m$source_id[full_m$rank_abs_M <= 5]))
named_m <- full_m[full_m$source_id %in% source_ids,
                  c("KO", "source_id", "delta_contribution_CPM", "LOPO_CPM_sign_reversals")]
other_m <- aggregate(delta_contribution_CPM ~ KO, full_m[!full_m$source_id %in% source_ids, ], sum)
other_m$source_id <- "Other"
other_m$LOPO_CPM_sign_reversals <- NA_integer_
shown_m <- rbind(named_m, other_m[names(named_m)])
total_m <- aggregate(delta_contribution_CPM ~ KO, full_m, sum)
check_m <- aggregate(delta_contribution_CPM ~ KO, shown_m, sum)
stopifnot(nrow(shown_m) == 32L, isTRUE(all.equal(check_m, total_m)))

# Panel B
pot_sources <- read_tsv(paths["pots"])
ben <- subset(pot_sources, KO == "K05550" & condition == "HB150" & planting == 1)
stopifnot(nrow(ben) == 6L * 810L, all(table(ben$day, ben$source_id) == 3L))
source_avg <- aggregate(cbind(contribution_CPM, fraction) ~ day + source_id, ben, mean)
source_avg$display_source <- ifelse(source_avg$source_id %in% c("G0728", "G0059"),
                                    source_avg$source_id, "Other")
b <- aggregate(contribution_CPM ~ day + display_source, source_avg, sum)
names(b)[3] <- "mean_CPM"
btotal <- aggregate(mean_CPM ~ day, b, sum)
bnet <- diff(btotal$mean_CPM)
change <- with(b, tapply(mean_CPM, display_source, diff))
stopifnot(round(bnet, 2) == 18.27,
          round(change["G0728"], 2) == -28.16,
          round(change["G0059"], 2) == 30.17)

# Panel C
totals <- read_tsv(paths["totals"])
metadata <- read_tsv(paths["metadata"])
alk <- merge(subset(totals, KO == "K00496"),
             subset(metadata, condition == "PHB500"),
             by = c("day", "sample_id"))
stopifnot(all(table(alk$day, alk$planting) == 3L))
alk$cpm <- 1e6 * alk$original_KO_total / alk$full_KO_total
pt_from_cells <- function(x, column) {
  stopifnot(nrow(x) == 4L, all(table(x$day, x$planting) == 1L))
  sum(ifelse(x$planting == 1L, 1, -1) * ifelse(x$day == 150L, 1, -1) * x[[column]])
}
net_pt <- pt_from_cells(aggregate(cpm ~ day + planting, alk, mean), "cpm")
ref <- subset(read_tsv(paths["source_means"]), KO == "K00496" & condition == "PHB500")
named_pt <- vapply(split(ref, ref$source_id), pt_from_cells, numeric(1), column = "archived_group_CPM")
pt <- data.frame(display_source = c(names(named_pt), "Other", "Net"),
                 PT_arithmetic_CPM = c(unname(named_pt), net_pt - sum(named_pt), net_pt))
stopifnot(setequal(names(named_pt), c("G0058", "G0059")),
          round(net_pt, 2) == 169.86, round(named_pt["G0058"], 2) == 125.90)

pretty <- function(x, signed = FALSE, digits = 2) {
  out <- sprintf(if (signed) paste0("%+.", digits, "f") else paste0("%.", digits, "f"), x)
  out[x == 0] <- if (digits == 2) "0.00" else "0.0"
  gsub("-", "\u2212", out, fixed = TRUE)
}

base <- ggplot2::theme_minimal(base_size = 9, base_family = "sans") +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "#E5E7EB", linewidth = 0.3),
    plot.title = ggplot2::element_text(size = 10, face = "bold", hjust = 0),
    plot.subtitle = ggplot2::element_text(size = 8, colour = "#374151"),
    axis.title = ggplot2::element_text(size = 8, colour = "#111827"),
    axis.text = ggplot2::element_text(size = 8, colour = "#1F2937"),
    legend.position = "bottom", legend.title = ggplot2::element_text(size = 7.5),
    legend.text = ggplot2::element_text(size = 7.5),
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    plot.caption = ggplot2::element_text(size = 7.2, hjust = 0, colour = "#374151"),
    plot.title.position = "plot", plot.caption.position = "plot",
    plot.background = ggplot2::element_rect(fill = "white", colour = NA),
    plot.margin = ggplot2::margin(6, 7, 6, 5))

source_order <- c(source_ids, "Other")
source_labels <- c("Unclassified Alcaligenaceae\n[G0667]", "Unclassified Oxalobacteraceae\n[G0688]",
                   "Pseudomonas", "Gordonia", "Paracoccus", "Bradyrhizobium", "Massilia", "Other sources")
shown_m$x <- match(shown_m$KO, ko_ids)
shown_m$y <- 9 - match(shown_m$source_id, source_order)
shown_m$label <- paste0(pretty(shown_m$delta_contribution_CPM, TRUE),
  ifelse(!is.na(shown_m$LOPO_CPM_sign_reversals) & shown_m$LOPO_CPM_sign_reversals > 0, "\u2020", ""))
total_m$x <- match(total_m$KO, ko_ids)
background <- data.frame(y = c(2, 4, 6, 8))

pa <- ggplot2::ggplot(shown_m, ggplot2::aes(x, y)) +
  ggplot2::geom_rect(data = background, ggplot2::aes(xmin = 0.5, xmax = 4.58,
    ymin = y - 0.47, ymax = y + 0.47), inherit.aes = FALSE, fill = "#F9FAFB", colour = NA) +
  ggplot2::geom_point(ggplot2::aes(x = x - 0.22, size = abs(delta_contribution_CPM), colour = source_id)) +
  ggplot2::geom_text(ggplot2::aes(x = x + 0.03, label = label), hjust = 0,
                      family = "sans", size = 2.65, colour = "#111827") +
  ggplot2::geom_hline(yintercept = 0.5, colour = "#BFC5CC", linewidth = 0.4) +
  ggplot2::geom_text(data = total_m, ggplot2::aes(x = x, y = 0, label = pretty(delta_contribution_CPM, TRUE)),
                      inherit.aes = FALSE, size = 2.7, family = "sans", fontface = "bold") +
  ggplot2::scale_color_manual(values = pal, guide = "none") +
  ggplot2::scale_size_area(max_size = 5.5, breaks = c(10, 30, 50), limits = c(0, 60),
                           name = "Absolute contribution CPM") +
  ggplot2::scale_x_continuous(breaks = 1:4, labels = gene_labels, position = "top",
                               limits = c(0.5, 4.58), expand = ggplot2::expansion(mult = 0)) +
  ggplot2::scale_y_continuous(breaks = 0:8, labels = c("Net M (CPM)", rev(source_labels)),
                               limits = c(-0.5, 8.55), expand = ggplot2::expansion(mult = 0)) +
  ggplot2::guides(size = ggplot2::guide_legend(nrow = 1, title.position = "left",
                                               override.aes = list(colour = "#6B7280"))) +
  ggplot2::labs(title = "A  Shared sources of the HB150-versus-None M contrast",
    subtitle = "Signed values are arithmetic contribution differences (CPM).", x = NULL, y = NULL,
    caption = "\u2020 Direction changed in whole-pot deletion checks. Other sources are not assigned a stability label.") +
  base + ggplot2::theme(panel.grid = ggplot2::element_blank(),
                         axis.text.y = ggplot2::element_text(lineheight = 0.95, size = 8),
                         axis.text.x = ggplot2::element_text(face = "bold", size = 8.5))

b$day_num <- match(b$day, c(60, 150))
b$label_x <- b$day_num + ifelse(b$day == 60, -0.08, 0.08)
b$label_hjust <- ifelse(b$day == 60, 1, 0)
pb <- ggplot2::ggplot(b, ggplot2::aes(day_num, mean_CPM, colour = display_source, group = display_source)) +
  ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 2.2) +
  ggplot2::geom_text(ggplot2::aes(x = label_x, label = pretty(mean_CPM), hjust = label_hjust),
                      family = "sans", size = 2.6, colour = "#111827") +
  ggplot2::scale_colour_manual(values = pal, breaks = c("G0728", "G0059", "Other"),
    labels = c("Pseudomonas", "Gordonia", "Other sources"), name = NULL) +
  ggplot2::scale_x_continuous(breaks = c(1, 2), labels = c("Day 60", "Day 150"),
                               limits = c(0.52, 2.50), expand = ggplot2::expansion(mult = 0)) +
  ggplot2::scale_y_continuous(limits = c(-6, 78), breaks = c(0, 20, 40, 60),
                               expand = ggplot2::expansion(mult = 0)) +
  ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE)) +
  ggplot2::labs(title = "B  benB/xylY | HB150, planted",
    subtitle = "Opposing source changes accompany a net increase.", x = NULL,
    y = "Mean contribution CPM",
    caption = paste0("Total CPM: ", pretty(btotal$mean_CPM[btotal$day == 60]), " \u2192 ",
      pretty(btotal$mean_CPM[btotal$day == 150]), " (net ", pretty(bnet, TRUE), ").")) +
  base + ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                         plot.subtitle = ggplot2::element_text(size = 7.5))

pt$order <- match(pt$display_source, c("Net", "Other", "G0059", "G0058"))
pt$label_x <- pt$PT_arithmetic_CPM + 5
pt$face <- ifelse(pt$display_source == "Net", "bold", "plain")
pc <- ggplot2::ggplot(pt, ggplot2::aes(PT_arithmetic_CPM, order)) +
  ggplot2::geom_vline(xintercept = 0, colour = "#6B7280", linewidth = 0.4) +
  ggplot2::geom_hline(yintercept = 1.5, colour = "#BFC5CC", linewidth = 0.35) +
  ggplot2::geom_col(ggplot2::aes(fill = display_source), orientation = "y", width = 0.53) +
  ggplot2::geom_text(ggplot2::aes(x = label_x, label = pretty(PT_arithmetic_CPM, TRUE), fontface = face),
                      hjust = 0, size = 2.6, family = "sans", colour = "#111827") +
  ggplot2::scale_fill_manual(values = c(pal, Net = "#111827"), guide = "none") +
  ggplot2::scale_y_continuous(breaks = 1:4,
    labels = c("Net PT", "Other sources", "Gordonia", "Mycobacterium"),
    limits = c(0.4, 4.65), expand = ggplot2::expansion(mult = 0)) +
  ggplot2::scale_x_continuous(breaks = c(0, 50, 100, 150, 200), limits = c(0, 225),
                               expand = ggplot2::expansion(mult = 0)) +
  ggplot2::labs(title = "C  alkB | PHB500, PT",
    subtitle = "PT = planted \u0394time \u2212 unplanted \u0394time",
    x = "Arithmetic PT contribution (CPM)", y = NULL,
    caption = "Mycobacterium CPM: 0.07 \u2192 147.98 (planted);\n0.14 \u2192 22.15 (unplanted).") + base +
  ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                  plot.subtitle = ggplot2::element_text(size = 7.5),
                  plot.title = ggplot2::element_text(size = 9.4, face = "bold"))

bottom <- patchwork::wrap_plots(pb, pc, ncol = 2, widths = c(1, 1.12), guides = "keep")
plot <- patchwork::wrap_plots(pa, patchwork::free(bottom), ncol = 1, heights = c(1.38, 1)) +
  patchwork::plot_annotation(caption = "Source CPM contrasts are descriptive relative contributions; they do not decompose model log2 effects.",
    theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 7.2, family = "sans", hjust = 0,
      colour = "#374151"), plot.margin = ggplot2::margin(4, 4, 4, 4)))

width <- 7.2
height <- 8.7
ragg::agg_png(file.path(out_dir, "figures", "Figure5.png"), width = width, height = height,
              units = "in", res = 600, background = "white")
print(plot)
invisible(grDevices::dev.off())
grDevices::cairo_pdf(file.path(out_dir, "figures", "Figure5.pdf"), width = width, height = height,
                     family = "sans", bg = "white", onefile = TRUE)
print(plot)
invisible(grDevices::dev.off())
ragg::agg_png(file.path(out_dir, "qa", "Figure5_preview.png"), width = width, height = height,
              units = "in", res = 150, background = "white")
print(plot)
invisible(grDevices::dev.off())
cat("Figure5 successfully rebuilt (4320x5220 @ 600 dpi)\n")
