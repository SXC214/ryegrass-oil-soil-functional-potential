# Package-backed Spearman association helper for exploratory Huang-style graphs.
# This file does not select graph nodes, threshold edges, or adjust P values.
# p_estimate is the package P estimate used to display the paper's P < 0.05 rule.
# For Monte Carlo tests only, p_guard is the package's 99% MC interval upper bound.
# The calling analysis uses p_guard for BH and separately reports the raw rule.
# p_guard is a conservative Monte Carlo precision safeguard, not the raw P value.
#
# References and API documentation:
# https://search.r-project.org/R/refmans/stats/html/cor.test.html
# https://search.r-project.org/CRAN/refmans/coin/html/CorrelationTests.html
# https://search.r-project.org/CRAN/refmans/coin/html/LocationTests.html
# https://search.r-project.org/CRAN/refmans/coin/html/pvalue-methods.html
# Hothorn et al. (2008), doi:10.18637/jss.v028.i08.
# No permutation distribution or P-value formula is implemented manually here.

pair_spearman <- function(x, y, seed, B = 99999L) {
  if (!is.numeric(x) || !is.numeric(y) || length(x) != length(y)) {
    stop("x and y must be numeric vectors with equal lengths.")
  }
  if (any(!is.finite(x)) || any(!is.finite(y))) {
    stop("Non-finite values are not permitted; no implicit pairwise deletion.")
  }
  if (length(seed) != 1L || !is.finite(seed) || seed < 0 ||
      seed > .Machine$integer.max || seed != as.integer(seed)) {
    stop("seed must be one non-negative integer within the R integer range.")
  }
  if (length(B) != 1L || !is.finite(B) || B < 1 ||
      B > .Machine$integer.max || B != as.integer(B)) {
    stop("B must be one positive integer within the R integer range.")
  }
  n <- length(x)
  nx <- length(unique(x))
  ny <- length(unique(y))
  empty_result <- function(method) {
    list(rho = NA_real_, p_estimate = NA_real_, p_guard = NA_real_,
         mc_lower = NA_real_, mc_upper = NA_real_, mc_B = 0L,
         method = method)
  }
  if (n < 3L) return(empty_result("not_estimable_fewer_than_3_observations"))
  if (nx < 2L || ny < 2L) {
    return(empty_result("not_estimable_constant_variable"))
  }

  rho <- unname(stats::cor(x, y, method = "spearman"))
  direct_result <- function(p, method) {
    p <- as.numeric(p)
    list(rho = rho, p_estimate = p, p_guard = p,
         mc_lower = p, mc_upper = p, mc_B = 0L, method = method)
  }

  # If a variable has two levels, its mid-ranks are affine to the group indicator.
  # Thus the Wilcoxon conditional rank statistic and Spearman's statistic agree
  # up to sign/scale. coin's two-sided absolute-standardized ordering removes
  # that sign difference and permits exact tied-data inference at every n here.
  if (nx == 2L || ny == 2L) {
    if (!requireNamespace("coin", quietly = TRUE)) stop("Package coin is required.")
    if (nx == 2L) {
      binary <- x
      other <- y
    } else {
      binary <- y
      other <- x
    }
    dat <- data.frame(
      other_rank = rank(other, ties.method = "average"),
      binary_group = factor(binary, levels = sort(unique(binary)))
    )
    fit <- coin::wilcox_test(
      other_rank ~ binary_group, data = dat,
      distribution = coin::exact(), alternative = "two.sided"
    )
    return(direct_result(
      coin::pvalue(fit), "coin_Wilcoxon_exact_binary_rank_equivalence"
    ))
  }

  # stats uses an exact AS89 distribution only for n < 10 without ties.
  # At larger n in this project (<=36), exact=TRUE invokes Edgeworth approximation.
  if (nx == n && ny == n) {
    fit <- stats::cor.test(x, y, method = "spearman", exact = TRUE,
                          alternative = "two.sided")
    method <- if (n < 10L) "stats_Spearman_AS89_exact_no_ties" else
      "stats_Spearman_AS89_Edgeworth_approximation_no_ties"
    return(direct_result(fit$p.value, method))
  }

  if (!requireNamespace("coin", quietly = TRUE)) stop("Package coin is required.")
  # Fix each pair's RNG independently without changing the caller's RNG stream.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  fit <- coin::spearman_test(
    y ~ x, data = data.frame(x = x, y = y),
    distribution = coin::approximate(nresample = as.integer(B)),
    alternative = "two.sided"
  )
  package_p <- coin::pvalue(fit)
  mc_ci <- attr(package_p, "conf.int")
  if (length(mc_ci) != 2L || any(!is.finite(mc_ci))) {
    stop("coin did not return its expected finite Monte Carlo confidence interval.")
  }
  if (!isTRUE(all.equal(as.numeric(attr(mc_ci, "conf.level")), 0.99))) {
    stop("Unexpected Monte Carlo confidence level; expected coin's 99% interval.")
  }
  list(
    rho = rho,
    p_estimate = as.numeric(package_p),
    p_guard = as.numeric(mc_ci[2L]),
    mc_lower = as.numeric(mc_ci[1L]),
    mc_upper = as.numeric(mc_ci[2L]),
    mc_B = as.integer(B),
    method = "coin_Spearman_MC_midrank_P_estimate_may_be_zero"
  )
}
