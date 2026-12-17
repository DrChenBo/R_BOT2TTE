#' Expected number of events under uniform accrual
#'
#' Computes the expected total number of events when `n_max` patients per arm
#' are accrued uniformly and followed for an additional period. Used only to
#' seed the event-count search; reported operating characteristics always come
#' from simulation.
#'
#' @param n_max Accrual cap per arm.
#' @param mu_0,mu_1 Median survival times (months) in control and experimental
#'   arms.
#' @param accrual_rate Patients per month per arm.
#' @param follow_up Additional follow-up after the last patient (months).
#' @return Expected total number of events across both arms.
#' @examples
#' expected_events(60, 12, 18, 5, 6)
#' @export
expected_events <- function(n_max, mu_0, mu_1, accrual_rate, follow_up) {
  A  <- n_max / accrual_rate
  fu <- A / 2 + follow_up
  pC <- 1 - exp(-log(2) / mu_0 * fu)
  pE <- 1 - exp(-log(2) / mu_1 * fu)
  n_max * (pC + pE)
}

#' Estimate accrual cap for a target event count
#'
#' Finds the smallest per-arm accrual cap whose expected event count reaches
#' `D`.
#'
#' @param D Target total number of events.
#' @param mu_0,mu_1 Median survival times (months).
#' @param accrual_rate Patients per month per arm.
#' @param follow_up Additional follow-up after the last patient (months).
#' @param start Optional starting accrual cap.
#' @param step Increment used in the search.
#' @param n_cap Maximum accrual cap considered.
#' @return Smallest per-arm accrual cap achieving the target.
#' @examples
#' estimate_nmax_for_events(44, 12, 18, 5, 6)
#' @export
estimate_nmax_for_events <- function(D, mu_0, mu_1, accrual_rate, follow_up,
                                     start = NULL, step = 4, n_cap = 2000) {
  n <- if (is.null(start)) max(4, ceiling(D / 1.5)) else start
  while (n <= n_cap) {
    if (expected_events(n, mu_0, mu_1, accrual_rate, follow_up) >= D) return(n)
    n <- n + step
  }
  stop("Cannot reach ", D, " expected events with n_cap = ", n_cap,
       " per arm; raise accrual_rate, follow_up or n_cap.")
}

#' Determine an event-driven two-stage design
#'
#' Searches the final event count `D` upward until the simulated power reaches
#' `1 - beta`. For each candidate `D`, the accrual cap is chosen so that the
#' expected event count under the alternative at least equals `D`, with an
#' additional buffer.
#'
#' @param mu_0,mu_1 Control and experimental median survival times (months)
#'   under the alternative.
#' @param accrual_rate Patients per month per arm.
#' @param follow_up Follow-up after the last patient (months).
#' @param alpha One-sided type I error target.
#' @param beta Type II error target.
#' @param prior_alpha Prior shape passed to [make_prior()].
#' @param lambda_seq Candidate lambda values.
#' @param gamma_seq Candidate gamma values.
#' @param nsim Number of trials per hypothesis.
#' @param n_mc Number of Monte Carlo samples per posterior evaluation.
#' @param interim_fraction Interim event count as a fraction of `D` when
#'   `d_interim` is `NULL`.
#' @param d_interim Optional fixed event schedule. When supplied, no `D`
#'   search is performed.
#' @param d_start,d_step Search start and increment for `D` (total events).
#' @param n_max_extra Accrual buffer as a fraction of the expected-events
#'   minimum.
#' @param prior_E_null Logical passed to [find_optimal_event()].
#' @param calendar_cap Optional hard calendar cap in months (`Inf` for none).
#' @param verbose Logical; print progress.
#' @return A list with `d_interim`, `n_max`, `optimal`, `oc_h0`, `oc_h1` and
#'   `expected_events_nmax`.
#' @examples
#' \donttest{
#' set.seed(9)
#' design <- design_two_stage_event(mu_0 = 12, mu_1 = 18,
#'   accrual_rate = 5, follow_up = 6, nsim = 100, n_mc = 200,
#'   verbose = FALSE)
#' design$d_interim
#' }
#' @export
design_two_stage_event <- function(mu_0, mu_1, accrual_rate, follow_up,
                                   alpha = 0.1, beta = 0.2,
                                   prior_alpha = 3,
                                   lambda_seq = seq(0.5, 0.975, by = 0.025),
                                   gamma_seq  = seq(0, 1, by = 0.1),
                                   nsim = 2000, n_mc = 10000,
                                   interim_fraction = 0.6,
                                   d_interim = NULL,
                                   d_start = NULL, d_step = 4,
                                   n_max_extra = 0.15,
                                   prior_E_null = FALSE,
                                   calendar_cap = Inf,
                                   verbose = TRUE) {

  pr_C <- make_prior(mu_0, prior_alpha)
  pr_E <- make_prior(mu_1, prior_alpha)
  pa0 <- pr_C$a;  pb0 <- pr_C$b
  pa1 <- pr_E$a;  pb1 <- pr_E$b
  pr_E0 <- if (prior_E_null) make_prior(mu_0, prior_alpha) else pr_E
  pa1_0 <- pr_E0$a; pb1_0 <- pr_E0$b

  if (verbose) {
    if (prior_alpha > 1) {
      cat(sprintf("Prior on the mean: mu_C ~ IG(%g, %g) [mean %g], mu_E ~ IG(%g, %g) [mean %g]\n",
                  pa0, pb0, mu_0, pa1, pb1, mu_1))
    } else {
      cat(sprintf("Prior on the mean: mu_C ~ IG(%g, 0), mu_E ~ IG(%g, 0)  [improper / Jeffreys]\n",
                  pa0, pa1))
    }
  }

  # Schoenfeld seed for the required number of events.
  z_a <- qnorm(1 - alpha); z_b <- qnorm(1 - beta)
  d_schoenfeld <- 4 * (z_a + z_b)^2 / (log(mu_1 / mu_0))^2
  if (verbose) cat(sprintf("Schoenfeld seed: D = %.1f events\n", d_schoenfeld))

  fixed <- !is.null(d_interim)
  if (fixed) {
    stopifnot(length(d_interim) >= 1L,
              all(diff(d_interim) > 0),
              identical(d_interim[length(d_interim)], max(d_interim)))
    D <- max(d_interim)
  } else {
    D <- if (is.null(d_start)) max(10L, ceiling(d_schoenfeld / 2 / d_step) * d_step)
         else d_start
  }

  iter <- 0
  repeat {
    iter <- iter + 1
    d_int <- if (fixed) d_interim
             else {
               di <- max(4L, round(D * interim_fraction))
               if (di >= D) di <- max(2L, D - 2L)
               c(di, D)
             }

    # Accrual cap: enough to expect D events, plus a buffer.
    n_max <- estimate_nmax_for_events(D, mu_0, mu_1, accrual_rate, follow_up,
                                      start = ceiling((1 + n_max_extra) * D / 1.5))
    n_max <- ceiling(n_max * (1 + n_max_extra))

    if (verbose) {
      cat(sprintf("  [%d] D = %d events, %s, accrual cap = %d/arm (E[d] = %.1f)\n",
                  iter, D,
                  if (length(d_int) == 1) "single-stage"
                  else paste0("interim d = ", paste(d_int[-length(d_int)], collapse = ", ")),
                  n_max,
                  expected_events(n_max, mu_0, mu_1, accrual_rate, follow_up)))
    }

    result <- tryCatch(
      find_optimal_event(n_max, d_int, mu_0, mu_1,
                         accrual_rate, follow_up,
                         alpha = alpha, prior_alpha = prior_alpha,
                         lambda_seq = lambda_seq, gamma_seq = gamma_seq,
                         nsim = nsim, n_mc = n_mc, track = FALSE,
                         prior_E_null = prior_E_null,
                         calendar_cap = calendar_cap),
      error = function(e) { if (verbose) cat("    !! ", conditionMessage(e), "\n"); NULL }
    )

    if (is.null(result)) {
      if (fixed)
        stop("No valid (lambda, gamma) for the supplied d_interim: ",
             "relax alpha or widen the grid.")
      D <- D + d_step
      if (iter > 60) stop("Event-count search did not converge after 60 iterations.")
      next
    }

    oc <- eval_oc_event(n_max, d_int, mu_0, mu_1,
                        accrual_rate, follow_up,
                        result$optimal[1], result$optimal[2],
                        pa0, pb0, pa1, pb1,
                        nsim = nsim, n_mc = n_mc, dat_list = result$dat_h1,
                        calendar_cap = calendar_cap)

    if (verbose)
      cat(sprintf("       lambda=%.3f gamma=%.3f  TypeI=%.4f  Power=%.4f  E[d]=%.1f  E[N/arm]=%.1f\n",
                  result$optimal[1], result$optimal[2],
                  result$optimal[3], oc$reject, oc$avg_events, oc$avg_patients))

    achieved <- oc$reject >= 1 - beta

    if (fixed) {
      if (!achieved && verbose)
        warning(sprintf("power = %.3f < target %.3f; d_interim fixed, no event search.",
                        oc$reject, 1 - beta))
    } else {
      if (!achieved) {
        D <- D + d_step
        if (iter > 60) stop("Event-count search did not converge after 60 iterations.")
        next
      }
      if (verbose) cat("  => Target power achieved!\n")
    }

    return(list(
      d_interim    = d_int,
      n_max        = n_max,
      optimal      = result$optimal,
      oc_h0        = eval_oc_event(n_max, d_int, mu_0, mu_0,
                                   accrual_rate, follow_up,
                                   result$optimal[1], result$optimal[2],
                                   pa0, pb0, pa1_0, pb1_0,
                                   nsim = nsim, n_mc = n_mc,
                                   dat_list = result$dat_h0,
                                   calendar_cap = calendar_cap),
      oc_h1        = oc,
      expected_events_nmax = expected_events(n_max, mu_0, mu_1, accrual_rate, follow_up)
    ))
  }
}
