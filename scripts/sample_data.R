# Join the analysis inputs for each soil sample. Preserve the original decimal strings.
read_fields <- function(path) {
  read.delim(path, colClasses = "character", check.names = FALSE,
             quote = '"', fileEncoding = "UTF-8", comment.char = "")
}

sample_data <- function() {
  s <- read_fields("metadata/samples.tsv")
  ids <- s$sample_id
  stopifnot(nrow(s) == 72L, !anyNA(ids), !anyDuplicated(ids))

  align <- function(path, fields = character()) {
    x <- read_fields(path)
    if (anyDuplicated(x$sample_id) || !setequal(ids, x$sample_id))
      stop("Sample identifiers differ in ", path)
    x <- x[match(ids, x$sample_id), , drop = FALSE]
    for (key in fields) {
      if (!identical(s[[key]], x[[key]])) stop("Mismatch in ", path, " for ", key)
    }
    x
  }
  design <- c("pot_id", "day", "planting", "condition", "cell_id")
  treatments <- c(design, "treatment", "replicate")
  f <- align("functional/inputs/sample_metadata.tsv", c(treatments, "amendment"))
  ctx <- align("context/data/metadata.tsv", treatments)
  src <- align("sources/Source_NSTI/inputs/sample_metadata.tsv", design)
  s$weighted_NSTI <- align("functional/inputs/sample_NSTI.tsv")$weighted_NSTI
  stopifnot(identical(f$dose, s$dose_mg_per_pot),
            identical(ctx$material, s$amendment),
            all(is.finite(as.numeric(s$weighted_NSTI))),
            all(abs(as.numeric(s$weighted_NSTI) - as.numeric(src$sample_weighted_NSTI)) < 1e-12))

  chem <- read_fields("context/data/chemistry.tsv")
  units <- c(TPH = "%", OA01 = "mg/kg", OA23 = "mg/kg", OA26 = "mg/kg")
  stopifnot(setequal(chem$indicator, names(units)),
            all(chem$unit == units[chem$indicator]), all(is.finite(as.numeric(chem$value))))
  keys <- paste(s$pot_id, s$day)
  stopifnot(!anyDuplicated(keys))
  for (indicator in names(units)) {
    rows <- chem[chem$indicator == indicator, ]
    observed <- paste(rows$pot_id, rows$day)
    expected <- if (indicator == "TPH") keys else keys[s$planting == "1"]
    if (anyDuplicated(observed) || !setequal(observed, expected))
      stop("Unexpected pot or day for ", indicator)
    field <- if (indicator == "TPH") "TPH_percent" else paste0(indicator, "_mg_kg")
    s[[field]] <- rows$value[match(keys, observed)]
  }

  sizes <- c(KO = 83L, MetaCyc = 19L)
  for (type in names(sizes)) {
    m <- read_fields(paste0("metadata/", type, "_candidate_CPM_matrix.tsv"))
    stopifnot(nrow(m) == sizes[[type]], !anyDuplicated(m$feature), !anyNA(m$feature),
              !anyDuplicated(names(m)), setequal(names(m), c("feature", ids)))
    values <- t(as.matrix(m[, ids, drop = FALSE]))
    stopifnot(all(is.finite(as.numeric(values))), all(as.numeric(values) >= 0))
    s[paste0(type, "_CPM_", m$feature)] <- as.data.frame(values, stringsAsFactors = FALSE)
  }
  s
}

if (sys.nframe() == 0L) {
  out <- sample_data()
  dir.create("generated", showWarnings = FALSE)
  write.table(out, "generated/sample_data.tsv", row.names = FALSE, quote = FALSE,
              sep = "\t", na = "NA", fileEncoding = "UTF-8")
  message("Wrote ", nrow(out), " samples to generated/sample_data.tsv")
}
