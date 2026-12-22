# Recompute the Fig. 5 source-specific NSTI summaries from the bundled inputs.
# Usage: Rscript reproduce.R [output-directory]
# Input/figure identities are resolved relative to this script, independent of the working directory.
options(stringsAsFactors = FALSE, digits = 16)
stopifnot(identical(Sys.setlocale("LC_COLLATE", "C"), "C"))
cli <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", grep("^--file=", cli, value = TRUE))
stopifnot(length(script_path) == 1L)
root <- dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
inputs <- file.path(root, "inputs")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
out <- if (length(args)) args[1] else file.path(root, "checked_results")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
rd <- function(name) {
    path <- file.path(inputs, name)
    con <- if (grepl("[.]gz$", name)) gzfile(path, "rt") else file(path, "rt", encoding = "UTF-8")
    on.exit(close(con))
    utils::read.delim(con, check.names = FALSE, na.strings = "NA")
}
wt <- function(x, name) {
    utils::write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA",
                       fileEncoding = "UTF-8", eol = "\n")
}
fkey <- function(...) do.call(paste, c(list(...), sep = "|"))
divide <- function(x, y) if (y > 0) x/y else NA_real_
weighted_quantiles <- function(x, w, probs = c(0.10, 0.50, 0.90)) {
    if (!length(x)) return(rep(NA_real_, length(probs)))
    i <- order(x)
    cdf <- cumsum(w[i])/sum(w[i])
    vapply(probs, function(p) x[i[which(cdf >= p)[1L]]], numeric(1))
}
safe <- function(x, f) if (length(x)) f(x) else NA_real_
fig <- rd("figure5_targets.tsv")
lineage <- rd("lineage_dictionary.tsv")
traits <- rd("sequence_traits.tsv.gz")
aq <- rd("sequence_abundance.tsv.gz")
sm <- rd("sample_metadata.tsv")
total <- rd("sample_KO_totals.tsv")
archive <- rd("archive_comparison.tsv.gz")
cw <- rd("figure5_contrast_weights.tsv")
sel <- unique(fig[c("KO", "gene", "source_id")])
stopifnot(sum(fig$figure == "5") == 32L, sum(fig$figure == "S4") == 23L, nrow(sel) == 30L,
          nrow(sm) == 72L, length(unique(sm$pot_id)) == 36L,
          !anyDuplicated(sm$sample_id), !anyDuplicated(sel[c("KO","source_id")]),
          !anyDuplicated(traits[c("day","prediction_id")]), !anyDuplicated(traits[c("day","sequence_sha256")]),
          !anyDuplicated(aq[c("day","prediction_id","sample_id")]),
          all(sel$source_id %in% lineage$source_id), all(traits$source_id %in% lineage$source_id),
          all(is.finite(aq$normalized_abundance) & aq$normalized_abundance >= 0),
          all(is.finite(traits$marker_16S_copies) & traits$marker_16S_copies > 0),
          !anyDuplicated(total[c("day","sample_id","KO")]), nrow(total) == nrow(sm)*length(unique(sel$KO)))
stopifnot(max(abs(sm$sample_weighted_NSTI - sm$all_retained_NSTI_weighted_sum/sm$all_retained_normalized_abundance)) < 1e-12)
shared <- rd("shared_sequence_pairs.tsv.gz")
shared_expected <- rd("shared_exact_sequence_trait_audit.tsv")
stopifnot(!anyDuplicated(shared$sequence_sha256))
for (r in seq_len(nrow(shared_expected))) {
    measure <- shared_expected$variable[r]
    delta <- abs(shared[[paste0(measure,"_60")]] - shared[[paste0(measure,"_150")]])
    stopifnot(length(delta) == shared_expected$exact_shared_sequences[r],
              sum(is.finite(delta)) == shared_expected$matched_nonmissing[r],
              sum(delta > 0, na.rm = TRUE) == shared_expected$n_different[r],
              abs(max(delta, na.rm = TRUE) - shared_expected$max_absolute_difference[r]) < 1e-12)
}
all_pots <- list()
all_positive <- list()
for (d in sort(unique(sm$day))) {
    s <- sm[sm$day == d, ]
    t <- traits[traits$day == d, ]
    a <- aq[aq$day == d, ]
    i <- match(a$prediction_id, t$prediction_id)
    j <- match(a$sample_id, s$sample_id)
    stopifnot(!anyNA(i), !anyNA(j),
              max(abs(a$normalized_abundance - round(a$input_reads/t$marker_16S_copies[i], 2))) < 1e-10)
    Q <- matrix(0, nrow(t), nrow(s))
    Q[cbind(i,j)] <- a$normalized_abundance
    for (p in seq_len(nrow(sel))) {
        ko <- sel$KO[p]
        sid <- sel$source_id[p]
        ix <- which(t$source_id == sid & t[[ko]] > 0)
        ko_values <- total[total$day == d & total$KO == ko, ]
        kt <- ko_values$original_KO_total[match(s$sample_id, ko_values$sample_id)]
        stopifnot(all(is.finite(kt)), all(kt >= 0))
        for (k in seq_len(nrow(s))) {
            score <- Q[ix, k] * t[[ko]][ix]
            pos <- score > 0
            dist <- t$metadata_NSTI[ix[pos]]
            score <- score[pos]
            has <- is.finite(dist) & dist >= 0
            amt <- sum(score)
            matched <- sum(score[has])
            nd <- dist[has]
            w <- score[has]
            qu <- weighted_quantiles(nd, w)
            pot <- data.frame(day = d, sample_id = s$sample_id[k], pot_id = s$pot_id[k],
                planting = s$planting[k], condition = s$condition[k], cell_id = s$cell_id[k],
                KO = ko, gene = sel$gene[p], source_id = sid, n_contributing_sequences = sum(pos),
                n_sequences_with_NSTI = sum(has), source_amount = amt, matched_amount = matched,
                matched_contribution_fraction = divide(matched, amt),
                source_CPM = 1e6 * amt / s$full_KO_total[k],
                source_fraction_of_KO = divide(amt, kt[k]),
                source_weighted_NSTI = if (length(w)) stats::weighted.mean(nd, w) else NA_real_,
                contributor_NSTI_min = safe(nd, min), contributor_NSTI_p10 = qu[1],
                contributor_NSTI_p50 = qu[2], contributor_NSTI_p90 = qu[3], contributor_NSTI_max = safe(nd, max),
                largest_sequence_fraction = if (length(score)) max(score)/amt else NA_real_)
            all_pots[[length(all_pots) + 1L]] <- pot
            if (length(score)) {
                all_positive[[length(all_positive) + 1L]] <- data.frame(day = d, sample_id = s$sample_id[k],
                    cell_id = s$cell_id[k], KO = ko, source_id = sid, prediction_id = t$prediction_id[ix[pos]],
                    metadata_NSTI = dist, source_amount = score, fraction_of_pot_source = score/amt,
                    fraction_of_matched_pot_source = ifelse(has & matched > 0, score/matched, NA_real_))
            }
        }
    }
}
pots <- do.call(rbind, all_pots)
positive <- do.call(rbind, all_positive)
pots <- pots[order(pots$day, pots$cell_id, pots$sample_id, pots$KO, pots$source_id), ]
stopifnot(nrow(pots) == nrow(sel)*nrow(sm), !anyDuplicated(pots[c("day","sample_id","KO","source_id")]),
          all(pots$n_sequences_with_NSTI <= pots$n_contributing_sequences),
          all(is.na(pots$source_weighted_NSTI) == (pots$matched_amount == 0)))

# Within a cell each measured pot counts equally. For the distribution of supporting distances,
# normalize matched sequence weights inside each pot before combining the pots.
summarize_level <- function(pots, positive, strata) {
    k <- c(strata, "KO","source_id")
    pk <- do.call(fkey, unname(as.list(pots[k])))
    sk <- do.call(fkey, unname(as.list(positive[k])))
    pp <- split(seq_len(nrow(pots)), pk)
    qq <- split(seq_len(nrow(positive)), sk)
    result <- lapply(names(pp), function(key) {
        rows <- pots[pp[[key]], ]
        rr <- positive[qq[[key]], , drop = FALSE]
        rr <- rr[!is.na(rr$prediction_id), , drop = FALSE]
        ok <- is.finite(rr$fraction_of_matched_pot_source) & is.finite(rr$metadata_NSTI)
        nsti <- rows$source_weighted_NSTI[is.finite(rows$source_weighted_NSTI)]
        dist <- rr$metadata_NSTI[ok]
        mix <- rr$fraction_of_matched_pot_source[ok]
        qu <- weighted_quantiles(dist, mix)
        mean_nsti <- safe(nsti, mean)
        if (length(mix)) stopifnot(abs(stats::weighted.mean(dist, mix) - mean_nsti) < 1e-12)
        coverage <- rows$matched_contribution_fraction[is.finite(rows$matched_contribution_fraction)]
        cbind(rows[1L, c(strata, "KO","gene","source_id"), drop = FALSE], data.frame(
            n_pots = nrow(rows), n_positive_pots = sum(rows$source_amount > 0),
            n_pots_with_NSTI = length(nsti), distinct_contributing_sequences = length(unique(rr$prediction_id)),
            distinct_sequences_with_NSTI = length(unique(rr$prediction_id[ok])),
            matched_contribution_fraction_min = safe(coverage, min),
            matched_contribution_fraction_max = safe(coverage, max),
            mean_source_CPM = mean(rows$source_CPM),
            mean_source_fraction_of_KO = if (all(is.na(rows$source_fraction_of_KO))) NA_real_ else mean(rows$source_fraction_of_KO, na.rm = TRUE),
            mean_pot_source_NSTI = mean_nsti, min_pot_source_NSTI = safe(nsti, min), max_pot_source_NSTI = safe(nsti, max),
            contributor_NSTI_min = safe(dist, min), contributor_NSTI_p10 = qu[1], contributor_NSTI_p50 = qu[2],
            contributor_NSTI_p90 = qu[3], contributor_NSTI_max = safe(dist, max)))
    })
    do.call(rbind, result)
}
groups <- summarize_level(pots, positive, c("day","cell_id"))
groups <- merge(unique(sm[c("day","cell_id","planting","condition")]), groups, by = c("day","cell_id"))
groups <- groups[order(groups$day, groups$cell_id, groups$KO, groups$source_id), ]
by_batch <- summarize_level(pots, positive, "day")
by_batch <- by_batch[order(by_batch$day, by_batch$KO, by_batch$source_id), ]
stopifnot(nrow(groups) == nrow(sel)*24L, all(groups$n_pots == 3L), nrow(by_batch) == nrow(sel)*2L, all(by_batch$n_pots == 36L))

contrast <- fig
contrast$reconstructed_delta_CPM <- vapply(seq_len(nrow(fig)), function(i) {
    weight <- cw[cw$contrast_id == fig$contrast_id[i], ]
    g <- groups[groups$KO == fig$KO[i] & groups$source_id == fig$source_id[i], ]
    value <- g$mean_source_CPM[match(weight$cell_id, g$cell_id)]
    stopifnot(nrow(weight) > 0L, !anyNA(value), !anyDuplicated(weight$cell_id))
    sum(value * weight$weight)
}, numeric(1))
contrast$abs_CPM_error <- abs(contrast$reconstructed_delta_CPM - contrast$archived_delta_CPM)
group_ref <- rd("figure5_reference_cell_means.tsv")
group_ref <- merge(group_ref, groups[c("day","planting","condition","KO","source_id","mean_source_CPM")],
    by = c("day","planting","condition","KO","source_id"))
group_ref$abs_CPM_error <- abs(group_ref$archived_group_CPM - group_ref$mean_source_CPM)
stopifnot(nrow(group_ref) == 12L && max(group_ref$abs_CPM_error) < 1e-8)
ak <- c("day","sample_id","KO","source_id")
stopifnot(!anyDuplicated(archive[ak]), nrow(archive) == nrow(pots))
comp <- merge(pots[c(ak, "source_amount","source_CPM")], archive, by = ak)
stopifnot(nrow(comp) == nrow(pots))
comp$abs_amount_error <- abs(comp$source_amount - comp$archived_amount)
comp$abs_CPM_error <- abs(comp$source_CPM - comp$archived_source_CPM)
checks <- data.frame(n_sample_KO_source_rows = nrow(comp), n_archive_rows = nrow(archive), n_group_rows = nrow(groups),
    n_figure5_named_contrasts = sum(contrast$figure == "5"), n_figure5_BC_named_cell_means = nrow(group_ref),
    n_figureS4_named_contrasts = sum(contrast$figure == "S4"), n_positive_source_sample_rows = sum(pots$source_amount > 0),
    n_rows_with_defined_NSTI = sum(is.finite(pots$source_weighted_NSTI)),
    n_positive_sequence_sample_KO_records = nrow(positive),
    n_positive_records_with_NSTI = sum(is.finite(positive$metadata_NSTI)),
    max_abs_archive_source_amount_error = max(comp$abs_amount_error), max_abs_archive_source_CPM_error = max(comp$abs_CPM_error),
    max_abs_figure_delta_CPM_error = max(contrast$abs_CPM_error),
    max_abs_figure5_BC_cell_mean_CPM_error = max(group_ref$abs_CPM_error))
stopifnot(checks$max_abs_archive_source_amount_error < 1e-7, checks$max_abs_archive_source_CPM_error < 1e-8,
          checks$max_abs_figure_delta_CPM_error < 1e-8)
wt(pots, "per_pot.tsv")
wt(groups, "per_treatment_cell.tsv")
wt(by_batch, "per_batch.tsv")
examples <- with(groups, (source_id == "G0667" & condition %in% c("none","HB150")) |
    (KO == "K05550" & condition == "HB150" & planting == 1L & source_id %in% c("G0728","G0059")) |
    (KO == "K00496" & condition == "PHB500" & source_id %in% c("G0058","G0059")))
stopifnot(sum(examples) == 44L)
wt(groups[examples, ], "manuscript_examples.tsv")
batch_matching <- do.call(rbind, lapply(sort(unique(pots$day)), function(d) {
    rows <- pots[pots$day == d, ]
    seqs <- positive[positive$day == d, ]
    pos <- rows$source_amount > 0
    data.frame(day = d, sample_KO_source_rows = nrow(rows), positive_source_rows = sum(pos),
        positive_rows_with_NSTI = sum(is.finite(rows$source_weighted_NSTI)), zero_source_rows = sum(!pos),
        contributing_sequence_KO_sample_records = nrow(seqs), records_with_NSTI = sum(is.finite(seqs$metadata_NSTI)),
        distinct_contributing_sequences = length(unique(seqs$prediction_id)),
        distinct_contributing_sequences_with_NSTI = length(unique(seqs$prediction_id[is.finite(seqs$metadata_NSTI)])),
        min_positive_pot_matched_fraction = min(rows$matched_contribution_fraction[pos]),
        max_positive_pot_matched_fraction = max(rows$matched_contribution_fraction[pos]))
}))
wt(batch_matching, "batch_matching.tsv")
wt(positive[order(positive$day, positive$sample_id, positive$KO, positive$source_id, positive$prediction_id), ],
    "positive_sequence_contributions.tsv")
wt(contrast, "figure5_contrast_check.tsv")
wt(group_ref, "figure5_cell_mean_check.tsv")
wt(checks, "reconstruction_check.tsv")
cat("Recovered", nrow(pots), "pot-level source records and", nrow(contrast),
    "named Fig. 5 and S4 contrasts. Maximum absolute errors in source CPM and displayed CPM differences:",
    format(checks$max_abs_archive_source_CPM_error, scientific = TRUE), "and",
    format(checks$max_abs_figure_delta_CPM_error, scientific = TRUE), "\n")
