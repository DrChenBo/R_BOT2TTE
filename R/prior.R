#' Inverse-gamma prior for median survival
#'
#' Creates the inverse-gamma prior used by the original BOP2 implementation.
#' The prior is specified through the prior mean of the MEDIAN progression-free
#' survival; internally all calculations use the mean survival scale, where the
#' rate is multiplied by `1 / log(2)`. This factor cancels in the two-arm
#' comparison.
#'
#' For `prior_alpha > 1`, the rate is calibrated so that the prior mean on the
#' median scale equals `mu_hyp`. For `0 <= prior_alpha <= 1` the prior is
#' improper/non-informative and the rate is set to zero; `prior_alpha = 0`
#' gives Jeffreys prior.
#'
#' @param mu_hyp Positive prior mean of median progression-free survival
#'   (months).
#' @param prior_alpha Prior shape. Use `3` for the informative prior of
#'   Zhou et al. (2020), or `0` for Jeffreys prior.
#' @return A named list with shape `a` and rate `b` on the mean survival scale.
#' @examples
#' make_prior(6, 3)
#' make_prior(6, 0)
#' @export
make_prior <- function(mu_hyp, prior_alpha = 3) {
  stopifnot(is.numeric(mu_hyp), length(mu_hyp) == 1L, is.finite(mu_hyp), mu_hyp > 0,
            is.numeric(prior_alpha), length(prior_alpha) == 1L,
            is.finite(prior_alpha), prior_alpha >= 0)
  # The calibration b = mu_hyp*(alpha-1)/log(2) only exists for alpha > 1
  # (E[IG] = b/(alpha-1)). For alpha <= 1 the prior is non-informative and
  # the only meaningful rate is 0.
  b <- if (prior_alpha > 1) mu_hyp * (prior_alpha - 1) / log(2) else 0
  list(a = prior_alpha, b = b)
}
