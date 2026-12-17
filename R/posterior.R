#' Posterior probability that the experimental median is shorter
#'
#' Computes `P(mu_tilde_E < mu_tilde_C | data)` under the
#' exponential-inverse-gamma model. With `X = 1/mu_E ~ Gamma(pa1, pb1)` and
#' `Y = 1/mu_C ~ Gamma(pa0, pb0)`, the exact probability is
#' `pbeta(pb1/(pb0+pb1), pa1, pa0, lower.tail = FALSE)`. The event-driven
#' implementation does not change this function: it only receives the
#' sufficient statistics `(d_j, S_j)` of the data passed by the caller.
#'
#' @param obs_E,evt_E Observed times and event indicators for the experimental
#'   arm.
#' @param obs_C,evt_C Observed times and event indicators for the control arm.
#' @param prior_a0,prior_b0 Shape and rate of the control-arm prior on the
#'   mean survival scale.
#' @param prior_a1,prior_b1 Shape and rate of the experimental-arm prior on
#'   the mean survival scale.
#' @param n_mc Number of Monte Carlo draws when `method = "mc"`.
#' @param method Either `"exact"` (beta closed form) or `"mc"`.
#' @return A numeric scalar in `[0, 1]`.
#' @examples
#' set.seed(6)
#' post_prob(c(1, 2), c(1, 0), c(2, 1), c(1, 1),
#'           3, 6 / log(2), 3, 9 / log(2))
#' post_prob(c(1, 2), c(1, 0), c(2, 1), c(1, 1),
#'           3, 6 / log(2), 3, 9 / log(2), n_mc = 1000, method = "mc")
#' @export
post_prob <- function(obs_E, evt_E, obs_C, evt_C,
                      prior_a0, prior_b0, prior_a1, prior_b1,
                      n_mc = 10000, method = c("exact", "mc")) {
  method <- match.arg(method)

  if (length(obs_E) != length(evt_E) || length(obs_C) != length(evt_C))
    stop("obs_* and evt_* must have equal length within each arm.")
  if (anyNA(obs_E) || anyNA(evt_E) || anyNA(obs_C) || anyNA(evt_C))
    stop("obs_*/evt_* must not contain NA.")

  d0 <- sum(evt_C); S0 <- sum(obs_C)
  d1 <- sum(evt_E); S1 <- sum(obs_E)
  pa0 <- prior_a0 + d0;  pb0 <- prior_b0 + S0
  pa1 <- prior_a1 + d1;  pb1 <- prior_b1 + S1

  if (method == "mc") {
    inv_mu0 <- rgamma(n_mc, shape = pa0, rate = pb0)
    inv_mu1 <- rgamma(n_mc, shape = pa1, rate = pb1)
    return(mean(inv_mu1 > inv_mu0))
  }

  pbeta(pb1 / (pb0 + pb1), shape1 = pa1, shape2 = pa0, lower.tail = FALSE)
}
