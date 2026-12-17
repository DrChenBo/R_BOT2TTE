#' Print an event-driven design summary
#'
#' Prints a human-readable summary of an event-driven two-stage design,
#' including hypotheses, priors, event schedule, accrual cap, optimal boundary
#' parameters and operating characteristics.
#'
#' @param design A design list returned by [design_two_stage_event()].
#' @param mu_0,mu_1 Hypothesised control and experimental median survival
#'   times (months).
#' @param alpha One-sided type I error target.
#' @param beta Type II error target.
#' @param prior_alpha Prior shape used in the design.
#' @return Invisibly, `NULL`.
#' @examples
#' design <- list(
#'   d_interim = c(26, 44), n_max = 67,
#'   optimal = c(0.90, 0.50, 0.0892, 0.8111),
#'   expected_events_nmax = 55.4,
#'   oc_h0 = list(reject = 0.0892, earlystop = 0.5,
#'                avg_events = 30, avg_patients = 50, avg_duration = 20),
#'   oc_h1 = list(reject = 0.8111, earlystop = 0.1,
#'                avg_events = 42, avg_patients = 65, avg_duration = 25)
#' )
#' invisible(capture.output(
#'   print_design_event(design, mu_0 = 12, mu_1 = 18, alpha = 0.1, beta = 0.2)
#' ))
#' @export
print_design_event <- function(design, mu_0, mu_1, alpha, beta, prior_alpha = 3) {
  cat(paste(rep("\n", 2), collapse = ""))
  cat(paste(rep("=", 64), collapse = ""), "\n")
  cat("  BOP2 TWO-ARM RCT DESIGN SUMMARY -- EVENT-DRIVEN\n")
  cat(paste(rep("=", 64), collapse = ""), "\n")
  cat("  Hypotheses:\n")
  cat(sprintf("    H0: median_PFS(E) <= median_PFS(C) = %g months\n", mu_0))
  cat(sprintf("    H1: median_PFS(E) = %g months, median_PFS(C) = %g months\n", mu_1, mu_0))
  cat(sprintf("  Error rates: alpha = %.2f (one-sided), beta = %.2f (power = %.0f%%)\n",
              alpha, beta, (1 - beta) * 100))
  cat("  Prior on the MEAN survival time, mu ~ IG(shape a, rate b):\n")
  prC <- make_prior(mu_0, prior_alpha)
  prE <- make_prior(mu_1, prior_alpha)
  if (prior_alpha > 1) {
    cat(sprintf("    control     : IG(%g, %g)   prior mean = %g months (= mu_0)\n",
                prC$a, prC$b, mu_0))
    cat(sprintf("    experimental: IG(%g, %g)   prior mean = %g months (= mu_1)\n",
                prE$a, prE$b, mu_1))
  } else {
    cat(sprintf("    control     : IG(%g, 0)  improper / non-informative\n", prC$a))
    cat(sprintf("    experimental: IG(%g, 0)  improper / non-informative\n", prE$a))
    cat("    (a = 0 is Jeffreys: posterior on 1/mu is Gamma(d, S), exact and stable)\n")
  }
  cat("  Design:\n")
  cat(sprintf("    Analyses (events) = %s\n", paste(design$d_interim, collapse = ", ")))
  cat(sprintf("    Final D           = %d events\n", max(design$d_interim)))
  cat(sprintf("    Accrual cap       = %d /arm (%d total)\n", design$n_max, 2 * design$n_max))
  cat(sprintf("    Expected events   = %.1f at cap\n", design$expected_events_nmax))
  cat(sprintf("    lambda            = %.4f\n", design$optimal[1]))
  cat(sprintf("    gamma             = %.4f\n", design$optimal[2]))
  cat("  Operating Characteristics:\n")
  cat(sprintf("    Type I error      = %.4f  (target <= %.2f)\n", design$oc_h0$reject, alpha))
  cat(sprintf("    Power             = %.4f  (target >= %.2f)\n", design$oc_h1$reject, 1 - beta))
  cat(sprintf("    Early stop H0     = %.1f%%\n", design$oc_h0$earlystop * 100))
  cat(sprintf("    Early stop H1     = %.1f%%\n", design$oc_h1$earlystop * 100))
  cat(sprintf("    Avg events H0     = %.1f\n", design$oc_h0$avg_events))
  cat(sprintf("    Avg events H1     = %.1f\n", design$oc_h1$avg_events))
  cat(sprintf("    Avg N/arm H0      = %.1f\n", design$oc_h0$avg_patients))
  cat(sprintf("    Avg N/arm H1      = %.1f\n", design$oc_h1$avg_patients))
  cat(sprintf("    Avg duration H0   = %.1f months\n", design$oc_h0$avg_duration))
  cat(sprintf("    Avg duration H1   = %.1f months\n", design$oc_h1$avg_duration))
  cat(paste(rep("=", 64), collapse = ""), "\n")
  invisible(NULL)
}
