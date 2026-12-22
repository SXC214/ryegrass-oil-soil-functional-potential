# Exact categorical color checks only; rendered near-color review is also required.
# No statistical analysis or figure/file modification is performed here.
validate_categorical_palette <- function(palette, reuse_policy, scope,
                                         categories = names(palette),
                                         reuse_reason = NULL) {
  fail <- function(text) stop(text, call. = FALSE)
  if (missing(reuse_policy) || length(reuse_policy) != 1L ||
      is.na(reuse_policy) || !reuse_policy %in% c("forbid", "allow_by_design"))
    fail("Declare reuse_policy explicitly: 'forbid' or 'allow_by_design'.")
  if (missing(scope) || !is.character(scope) || length(scope) != 1L ||
      is.na(scope) || !nzchar(trimws(scope)))
    fail("Declare the color-mapping scope explicitly.")
  if (reuse_policy == "allow_by_design" &&
      (!is.character(reuse_reason) || length(reuse_reason) != 1L ||
       is.na(reuse_reason) || !nzchar(trimws(reuse_reason))))
    fail("Intentional reuse requires a nonempty semantic reuse_reason.")
  if (!is.character(palette) || !length(palette) || is.null(names(palette)) ||
      anyNA(names(palette)) || any(!nzchar(trimws(names(palette)))) ||
      anyDuplicated(names(palette)))
    fail("Supply a character palette named by unique, nonempty category IDs.")
  categories <- unique(as.character(categories))
  if (!length(categories) || anyNA(categories) || any(!nzchar(trimws(categories))))
    fail("Supply the displayed category IDs; represent unknown categories explicitly.")
  absent <- setdiff(categories, names(palette))
  if (length(absent)) fail(paste("Missing colors for:", paste(absent, collapse = ", ")))
  chosen <- palette[categories]
  if (anyNA(chosen) || any(!nzchar(trimws(chosen)))) fail("Displayed colors cannot be missing or blank.")
  rgba <- tryCatch(grDevices::col2rgb(unname(chosen), alpha = TRUE),
                   error = function(e) fail(paste("Invalid R color:", conditionMessage(e))))
  normalized <- grDevices::rgb(rgba[1, ], rgba[2, ], rgba[3, ], rgba[4, ], maxColorValue = 255)
  names(normalized) <- categories
  groups <- split(categories, unname(normalized))
  duplicates <- groups[lengths(groups) > 1L]
  if (reuse_policy == "forbid" && length(duplicates)) {
    detail <- vapply(names(duplicates), function(key)
      paste0(key, " = ", paste(duplicates[[key]], collapse = " / ")), character(1))
    fail(paste0("Color reuse is FORBIDDEN in '", scope, "': ",
                paste(detail, collapse = "; "), ". Assign distinct colors before rendering."))
  }
  if (reuse_policy == "forbid" && any(rgba[4, ] == 0L))
    fail("Fully transparent color cannot distinguish a displayed category.")
  result <- list(scope = scope, reuse_policy = reuse_policy,
                 reuse_reason = if (reuse_policy == "allow_by_design") reuse_reason else NULL,
                 mapping = normalized, category_count = length(categories),
                 unique_rgba_count = length(groups), duplicate_groups = duplicates,
                 exact_check_passed = TRUE, rendered_distinguishability_review_required = TRUE)
  message(sprintf("Palette check passed: %s; %d categories, %d RGBA colors; policy=%s.",
                  scope, result$category_count, result$unique_rgba_count, reuse_policy))
  invisible(result)
}
