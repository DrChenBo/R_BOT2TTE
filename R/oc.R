#' Evaluate operating characteristics of an event-driven design
#'
#' Analysis `k` is triggered when `d_interim[k]` events have accumulated in
#' total across both arms. At that calendar time the analysis uses every
#' patient enrolled so far, and the futility boundary is
#' `C_k = 1 - lambda * (d_interim[k] / D)^gamma`, with `D = max(d_interim)`.
#'
#' A calendar safety net is applied: if the `d_k`-th event would occur after
#' the end of follow-up, the analysis is conducted at that administrative time
#' instead. The realised event count is reported in `avg_events`.
#'
#' @param n_max Accrual cap, patients per arm.
#' @param d_interim Vector of total event counts at each analysis; the last
#'   element is the final analysis (`D`).
#' @param mu_0,mu_1 True median survival times (months) under the evaluation
#'   scenario.
#' @param accrual_rate Patients per month per arm.
#' @param follow_up Follow-up after the last patient (months).
#' @param lambda,gamma Decision boundary parameters.
#' @param prior_a0,prior_b0,prior_a1,prior_b1 Prior parameters on the mean
#'   survival scale.
#' @param nsim Number of simulation replicates.
#' @param n_mc Number of Monte Carlo samples per posterior evaluation.
#' @param track Logical; print progress every 1000 replicates.
#' @param dat_list Optional list of pre-simulated trials. When supplied,
#'   `nsim` is set to `length(dat_list)`.
#' @param calendar_cap Optional hard calendar cap in months (`Inf` for none).
#' @return A list with `reject`, `earlystop`, `avg_patients`, `avg_duration`
#'   and `avg_events`.
#' @examples
#' set.seed(7)
#' eval_oc_event(n_max = 30, d_interim = c(10, 20), mu_0 = 12, mu_1 = 18,
#'               accrual_rate = 5, follow_up = 6, lambda = 0.9, gamma = 0.5,
#'               prior_a0 = 3, prior_b0 = 6 / log(2),
#'               prior_a1 = 3, prior_b1 = 9 / log(2),
#'               nsim = 10, n_mc = 200)
#' @export
eval_oc_event <- function(n_max, d_interim, mu_0, mu_1,
                          accrual_rate, follow_up,
                          lambda, gamma,
                          prior_a0, prior_b0, prior_a1, prior_b1,
                          nsim = 10000, n_mc = 10000, track = FALSE,
                          dat_list = NULL, calendar_cap = Inf) {

  if (!is.null(dat_list)) nsim <- length(dat_list)
  stopifnot(length(d_interim) >= 1L,
            all(diff(d_interim) > 0),
            identical(d_interim[length(d_interim)], max(d_interim)))

  D          <- max(d_interim)
  n_analyses <- length(d_interim)

  rej <- 0L; early <- 0L
  total_pts <- 0; total_dur <- 0; total_ev <- 0

  for (sim in seq_len(nsim)) {
    if (track && sim %% 1000 == 0) cat("  sim", sim, "/", nsim, "\n")

    dat <- if (is.null(dat_list)) sim_two_arm(n_max, mu_0, mu_1, accrual_rate, follow_up)
           else dat_list[[sim]]

    t_end    <- followup_end_time(dat, follow_up)
    stopped  <- FALSE
    last_nC  <- 0L; last_nE <- 0L; last_t <- 0; last_d <- 0L

    for (k in seq_len(n_analyses)) {
      d_k      <- d_interim[k]
      is_final <- (k == n_analyses)

      # Trigger: the calendar time of the d_k-th event.
      t_k <- event_time_at(dat, d_k)

      # Calendar safety net: cannot look beyond end of follow-up.
      cap <- t_end
      if (is.finite(calendar_cap)) cap <- min(cap, calendar_cap)
      if (!is.finite(t_k) || t_k > cap) t_k <- cap

      dC <- observed_data_by_time(dat$time_C, dat$arrival_C, t_k)
      dE <- observed_data_by_time(dat$time_E, dat$arrival_E, t_k)

      # Degenerate guard: no patient enrolled yet cannot happen for d_k >= 1
      # unless t_k was pulled to a time before any accrual.
      if (dC$n == 0L || dE$n == 0L) {
        last_nC <- dC$n; last_nE <- dE$n; last_t <- t_k; last_d <- 0L
        stopped <- TRUE
        if (k < n_analyses) early <- early + 1L
        break
      }

      pp <- post_prob(dE$obs, dE$evt, dC$obs, dC$evt,
                      prior_a0, prior_b0, prior_a1, prior_b1, n_mc)

      # Event-fraction boundary.
      cutoff <- 1 - lambda * (d_k / D)^gamma

      last_nC <- dC$n; last_nE <- dE$n
      last_t  <- t_k
      last_d  <- sum(dC$evt) + sum(dE$evt)

      if (pp > cutoff) {
        total_pts <- total_pts + (dC$n + dE$n) / 2
        total_dur <- total_dur + t_k
        total_ev  <- total_ev + last_d
        if (k < n_analyses) early <- early + 1L
        stopped <- TRUE
        break
      }
    }

    if (!stopped) {
      rej <- rej + 1L
      total_pts <- total_pts + (last_nC + last_nE) / 2
      total_dur <- total_dur + last_t
      total_ev  <- total_ev + last_d
    }
  }

  list(reject       = rej / nsim,
       earlystop    = early / nsim,
       avg_patients = total_pts / nsim,
       avg_duration = total_dur / nsim,
       avg_events   = total_ev / nsim)
}

#' Grid search for optimal boundary parameters
#'
#' Searches lambda ascending and gamma ascending. A lambda is stopped as soon
#' as its simulated type I error violates the one-sided 95 percent upper
#' confidence bound. Among feasible pairs the search selects the maximum
#' power, breaking ties in favour of the largest type I error.
#'
#' @param n_max Accrual cap, patients per arm.
#' @param d_interim Vector of total event counts at each analysis.
#' @param mu_0,mu_1 Control and experimental median survival times (months)
#'   under the null and alternative hypotheses.
#' @param accrual_rate Patients per month per arm.
#' @param follow_up Follow-up after the last patient (months).
#' @param alpha One-sided type I error target.
#' @param prior_alpha Prior shape passed to [make_prior()].
#' @param lambda_seq Candidate lambda values.
#' @param gamma_seq Candidate gamma values.
#' @param nsim Number of trials per hypothesis.
#' @param n_mc Number of Monte Carlo samples per posterior evaluation.
#' @param track Logical; print progress.
#' @param prior_E_null Logical. If `TRUE`, centre the experimental-arm prior
#'   under the null; the default retains the original conservative choice.
#' @param tol Tolerance below the maximum power for tie-breaking.
#' @param calendar_cap Optional hard calendar cap in months (`Inf` for none).
#' @return A list with `optimal`, `oc_mat`, `dat_h0` and `dat_h1`. The `optimal`
#'   vector contains lambda, gamma, type I error and power.
#' @examples
#' \donttest{
#' set.seed(8)
#' fit <- find_optimal_event(n_max = 40, d_interim = c(20, 40),
#'   mu_0 = 12, mu_1 = 18, accrual_rate = 5, follow_up = 6,
#'   nsim = 200, n_mc = 500, track = FALSE)
#' fit$optimal
#' }
#' @export
find_optimal_event <- function(n_max, d_interim, mu_0, mu_1,
                               accrual_rate, follow_up,
                               alpha = 0.1,
                               prior_alpha = 3,
                               lambda_seq = seq(0.5, 0.975, by = 0.025),
                               gamma_seq  = seq(0, 1, by = 0.1),
                               nsim = 5000, n_mc = 10000,
                               track = TRUE, prior_E_null = FALSE,
                               tol = 0.01, calendar_cap = Inf) {

  pr_C <- make_prior(mu_0, prior_alpha)
  pr_E <- make_prior(mu_1, prior_alpha)
  pa0 <- pr_C$a;  pb0 <- pr_C$b
  pa1 <- pr_E$a;  pb1 <- pr_E$b

  pr_E0 <- if (prior_E_null) make_prior(mu_0, prior_alpha) else pr_E
  pa1_0 <- pr_E0$a; pb1_0 <- pr_E0$b

  dat0 <- sim_trials(nsim, n_max, mu_0, mu_0, accrual_rate, follow_up)
  dat1 <- sim_trials(nsim, n_max, mu_0, mu_1, accrual_rate, follow_up)

  oc_mat <- NULL
  cut_start <- 1L

  for (j in seq_along(lambda_seq)) {
    if (track) cat("  lambda =", lambda_seq[j], "\n")
    ran_full <- FALSE

    for (k in cut_start:length(gamma_seq)) {
      lam <- lambda_seq[j]; gam <- gamma_seq[k]

      oc0 <- eval_oc_event(n_max, d_interim, mu_0, mu_0,
                           accrual_rate, follow_up, lam, gam,
                           pa0, pb0, pa1_0, pb1_0,
                           n_mc = n_mc, track = FALSE, dat_list = dat0,
                           calendar_cap = calendar_cap)

      # Conservative feasibility: both the point estimate and its one-sided
      # 95% upper limit must be below alpha.
      se0 <- sqrt(oc0$reject * (1 - oc0$reject) / max(1, length(dat0)))
      if (oc0$reject + 1.96 * se0 > alpha) break

      oc1 <- eval_oc_event(n_max, d_interim, mu_0, mu_1,
                           accrual_rate, follow_up, lam, gam,
                           pa0, pb0, pa1, pb1,
                           n_mc = n_mc, track = FALSE, dat_list = dat1,
                           calendar_cap = calendar_cap)

      oc_mat <- rbind(oc_mat, c(lam, gam, oc0$reject, oc1$reject))
      if (k == length(gamma_seq)) ran_full <- TRUE
    }

    if (ran_full) break
    cut_start <- max(k, 1L)
  }

  if (is.null(oc_mat))
    stop("No valid (lambda, gamma) found. Relax alpha or widen the grid.")

  colnames(oc_mat) <- c("lambda", "gamma", "typeI", "power")

  max_pow <- max(oc_mat[, "power"])
  cands   <- oc_mat[oc_mat[, "power"] >= max_pow - tol, , drop = FALSE]
  optimal <- if (nrow(cands) > 1)
               cands[which.max(cands[, "typeI"]), , drop = FALSE] else cands

  list(optimal = unname(optimal), oc_mat = oc_mat,
       dat_h0 = dat0, dat_h1 = dat1)
}
