library(BOP2TTE)

tol <- 1e-8
set.seed(20261214)

## Prior calibration -------------------------------------------------------
p0 <- make_prior(12, 0)
stopifnot(identical(p0$a, 0), identical(p0$b, 0))

p3 <- make_prior(12, 3)
stopifnot(isTRUE(all.equal(p3$a, 3, tolerance = tol)),
          isTRUE(all.equal(p3$b, 24 / log(2), tolerance = tol)))

## Event trigger and analysis set ------------------------------------------
dat <- sim_two_arm(80, 12, 12, 5, 6)
all_ev <- sort(c(dat$arrival_C + dat$time_C, dat$arrival_E + dat$time_E))

for (d_k in c(10L, 20L, 40L)) {
  tk <- event_time_at(dat, d_k)
  stopifnot(isTRUE(all.equal(tk, all_ev[d_k], tolerance = tol)))

  oC <- observed_data_by_time(dat$time_C, dat$arrival_C, tk)
  oE <- observed_data_by_time(dat$time_E, dat$arrival_E, tk)
  stopifnot(sum(oC$evt) + sum(oE$evt) == d_k)
  stopifnot(oC$n == sum(dat$arrival_C <= tk))
  stopifnot(oE$n == sum(dat$arrival_E <= tk))
  stopifnot(all(oC$obs >= 0), all(oE$obs >= 0))
}

stopifnot(is.infinite(event_time_at(dat, 10^6)))
stopifnot(isTRUE(all.equal(followup_end_time(dat, 6),
                           max(dat$arrival_C, dat$arrival_E) + 6,
                           tolerance = tol)))

## Posterior probability ---------------------------------------------------
obs_E <- c(1.2, 2.5, 3.1); evt_E <- c(1, 0, 1)
obs_C <- c(0.8, 1.9, 2.2, 4.0); evt_C <- c(1, 1, 0, 1)

pa0 <- 3; pb0 <- 6 / log(2)
pa1 <- 3; pb1 <- 9 / log(2)

pp_exact <- post_prob(obs_E, evt_E, obs_C, evt_C, pa0, pb0, pa1, pb1)
set.seed(11)
pp_mc <- post_prob(obs_E, evt_E, obs_C, evt_C, pa0, pb0, pa1, pb1,
                   n_mc = 20000, method = "mc")
stopifnot(abs(pp_exact - pp_mc) < 0.02)

pp_jeff <- post_prob(obs_E, evt_E, obs_C, evt_C, 0, 0, 0, 0)
pp_ref <- pbeta(sum(obs_E) / (sum(obs_E) + sum(obs_C)),
                sum(evt_E), sum(evt_C), lower.tail = FALSE)
stopifnot(isTRUE(all.equal(pp_jeff, pp_ref, tolerance = tol)))

## Analysis boundary -------------------------------------------------------
invisible(capture.output(ans <- conduct_analysis_event(
  data.frame(time = obs_E, event = evt_E),
  data.frame(time = obs_C, event = evt_C),
  D = 8, lambda = 0.9, gamma = 0.5,
  pa0, pb0, pa1, pb1, n_mc = 500)))

d_tot <- sum(evt_E) + sum(evt_C)
stopifnot(isTRUE(all.equal(ans$event_fraction, d_tot / 8, tolerance = tol)),
          isTRUE(all.equal(ans$threshold, 1 - 0.9 * (d_tot / 8)^0.5,
                           tolerance = tol)))
stopifnot(is.character(ans$decision), length(ans$decision) == 1L)

## Operating-characteristic smoke test ------------------------------------
oc <- eval_oc_event(n_max = 30, d_interim = c(10, 20),
                    mu_0 = 12, mu_1 = 18, accrual_rate = 5, follow_up = 6,
                    lambda = 0.9, gamma = 0.5,
                    pa0, pb0, pa1, pb1,
                    nsim = 20, n_mc = 200)

stopifnot(all(c("reject", "earlystop", "avg_patients", "avg_duration",
                "avg_events") %in% names(oc)))
stopifnot(length(oc$reject) == 1L, oc$reject >= 0, oc$reject <= 1)
stopifnot(length(oc$avg_events) == 1L, is.finite(oc$avg_events))

## Internal check ----------------------------------------------------------
stopifnot(isTRUE(suppressWarnings(self_check(verbose = FALSE))))
