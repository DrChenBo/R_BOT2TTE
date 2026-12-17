#' Conduct an interim or final event-driven analysis
#'
#' The futility boundary is driven by the NOMINAL event count planned for this
#' look, exactly as in `eval_oc_event()`:
#'   P(mu_tilde_E < mu_tilde_C | data) > 1 - lambda * (d_k / D)^gamma
#' A calendar-truncated look can therefore still use its planned d_k (pass it
#' as `d_k_nominal`), keeping the boundary the design was calibrated for.
#' `d_k_nominal` is capped at D, so an event over-run cannot produce cutoff < 0.
#' Use `final = TRUE` to mark a truncated last look as the final analysis;
#' otherwise finality is inferred from d_total >= D.
#'
#' @param data_E,data_C Two-column data frames with observed time and event
#'   indicator for the experimental and control arms.
#' @param D Planned total number of events for the final analysis.
#' @param lambda,gamma Boundary parameters from the design.
#' @param prior_a0,prior_b0,prior_a1,prior_b1 Prior parameters on the mean
#'   survival scale.
#' @param n_mc Number of Monte Carlo samples for posterior intervals.
#' @param d_k_nominal Planned (nominal) event count for this look; defaults to
#'   `min(d_total, D)`. Pass the planned d_k explicitly at a calendar-truncated
#'   look to preserve the design's boundary (and hence its type I error).
#' @param final Logical; force this look to be the final analysis. Defaults to
#'   `d_total >= D`.
#' @return Invisibly, a list containing posterior probability, threshold,
#'   realised and nominal event fractions, event and enrolment counts,
#'   decision, and posterior summaries. Medians are on the median-survival
#'   scale.
#' @examples
#' set.seed(10)
#' dat_E <- data.frame(time = c(2, 4, 6), event = c(1, 0, 1))
#' dat_C <- data.frame(time = c(1, 3, 5, 7), event = c(1, 1, 0, 1))
#' invisible(capture.output(res <- conduct_analysis_event(
#'   dat_E, dat_C, D = 8, lambda = 0.9, gamma = 0.5,
#'   3, 6 / log(2), 3, 9 / log(2), n_mc = 500)))
#' res$decision
#' @export
conduct_analysis_event <- function(data_E, data_C, D,
                                   lambda, gamma,
                                   prior_a0, prior_b0, prior_a1, prior_b1,
                                   n_mc = 10000,
                                   d_k_nominal = NULL,
                                   final = NULL) {

  d1 <- sum(data_E[, 2]); d0 <- sum(data_C[, 2])
  n_E <- nrow(data_E);    n_C <- nrow(data_C)
  d_total <- d0 + d1

  # Nominal information drives the boundary; the realised count is for
  # reporting only. eval_oc_event() compares pp with 1-lambda*(d_k/D)^gamma
  # using the PLANNED d_k, not the realised count. Using d_total here widens
  # the threshold when calendar truncation leaves fewer events than planned,
  # which inflates type I error. Capping at D also prevents cutoff < 0 when
  # the observed event count exceeds D.
  if (is.null(d_k_nominal)) d_k_nominal <- d_total
  d_k_nominal <- min(d_k_nominal, D)

  info_frac         <- d_total / D          # realised
  info_frac_nominal <- d_k_nominal / D      # planned (boundary basis)
  cutoff            <- 1 - lambda * info_frac_nominal^gamma

  # Finality: D events observed, or explicitly declared by the caller (e.g. a
  # calendar-truncated last look, which eval_oc_event() also treats as final).
  is_final <- if (is.null(final)) (d_total >= D) else isTRUE(final)

  pp <- post_prob(data_E[, 1], data_E[, 2],
                  data_C[, 1], data_C[, 2],
                  prior_a0, prior_b0, prior_a1, prior_b1, n_mc)

  decision <- if (pp > cutoff && is_final)  "Not Reject H0 (Final Analysis)"
              else if (pp <= cutoff && is_final) "Reject H0 (Final Analysis)"
              else if (pp > cutoff) "No-Go (Futility Stopping)"
              else "Go (Continue to Next Stage)"

  pa0 <- prior_a0 + d0; pb0 <- prior_b0 + sum(data_C[, 1])
  pa1 <- prior_a1 + d1; pb1 <- prior_b1 + sum(data_E[, 1])

  # With a non-informative prior and zero events in an arm the posterior on
  # 1/mu is Gamma(0, S), which is improper. The decision is still defined but
  # the credible intervals are not.
  proper <- (pa0 > 0 && pb0 > 0 && pa1 > 0 && pb1 > 0)

  if (proper) {
    # 1 / rgamma(shape, rate) is inverse-gamma(shape, rate). This avoids an
    # external dependency on the 'invgamma' package.
    mu0_samp  <- 1 / rgamma(n_mc, shape = pa0, rate = pb0)
    mu1_samp  <- 1 / rgamma(n_mc, shape = pa1, rate = pb1)
    med0_samp <- mu0_samp * log(2)
    med1_samp <- mu1_samp * log(2)
    hr_samp   <- mu0_samp / mu1_samp
  } else {
    med0_samp <- NA_real_; med1_samp <- NA_real_; hr_samp <- NA_real_
  }

  cat(paste(rep("=", 58), collapse = ""), "\n")
  cat(sprintf("  BOP2 Analysis (EVENT-DRIVEN) | enrolled E/C = %d / %d\n", n_E, n_C))
  cat(paste(rep("=", 58), collapse = ""), "\n")
  cat(sprintf("  Events: E = %d, C = %d, total = %d  (planned D = %d)\n", d1, d0, d_total, D))
  cat(sprintf("  Event fraction d/D (observed)     = %.4f\n", info_frac))
  cat(sprintf("  Event fraction d_k/D (nominal)    = %.4f  [boundary basis]\n", info_frac_nominal))
  cat(sprintf("  Analysis type                     = %s\n", if (is_final) "final" else "interim"))
  cat(sprintf("  P(mu_tilde_E < mu_tilde_C | data) = %.4f\n", pp))
  cat(sprintf("  Futility threshold                = %.4f\n", cutoff))
  cat(sprintf("  >>> Decision: %s\n", decision))
  cat(paste(rep("-", 58), collapse = ""), "\n")
  if (proper) {
    cat(sprintf("  Median PFS (control):      mean = %.2f, 95%% CrI = [%.2f, %.2f]\n",
                mean(med0_samp), quantile(med0_samp, 0.025), quantile(med0_samp, 0.975)))
    cat(sprintf("  Median PFS (experimental): mean = %.2f, 95%% CrI = [%.2f, %.2f]\n",
                mean(med1_samp), quantile(med1_samp, 0.025), quantile(med1_samp, 0.975)))
    cat(sprintf("  Hazard ratio (E/C), HR < 1 favors E: mean = %.3f, 95%% CrI = [%.3f, %.3f]\n",
                mean(hr_samp), quantile(hr_samp, 0.025), quantile(hr_samp, 0.975)))
  } else {
    cat("  [posterior improper: zero events in an arm with a non-informative prior]\n")
    cat("  [the decision above is still valid; the credible intervals are not]\n")
  }
  cat(sprintf("  Event rates: E = %.1f%%  |  C = %.1f%%\n",
              100 * d1 / max(n_E, 1), 100 * d0 / max(n_C, 1)))
  cat(paste(rep("=", 58), collapse = ""), "\n")

  qq <- function(x) if (all(is.na(x))) c(NA_real_, NA_real_)
                    else unname(quantile(x, c(0.025, 0.975)))
  invisible(list(
    posterior_prob = pp,
    threshold      = cutoff,
    event_fraction = info_frac,                  # realised d_total / D
    d_k_nominal    = d_k_nominal,                # planned look size (capped at D)
    event_fraction_nominal = info_frac_nominal,  # planned d_k / D (boundary basis)
    is_final       = is_final,
    d_E = d1, d_C = d0, d_total = d_total,
    n_E = n_E, n_C = n_C,
    decision       = decision,
    median_C = mean(med0_samp), median_C_ci = qq(med0_samp),
    median_E = mean(med1_samp), median_E_ci = qq(med1_samp),
    hr_mean  = mean(hr_samp),   hr_ci = qq(hr_samp)
  ))
}
