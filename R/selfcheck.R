#' Run internal consistency checks
#'
#' Verifies the structural properties of the event-driven implementation:
#' event counts are pinned at every look, the trigger time is the exact
#' calendar time of the requested event, the analysis set contains every
#' patient enrolled by that time, and the Jeffreys-prior posterior matches the
#' beta closed form.
#'
#' @param n_rep Reserved for compatibility; currently not used.
#' @param verbose Logical; print pass/fail for each check.
#' @return Invisibly, a single logical value indicating whether all checks
#'   passed.
#' @examples
#' self_check(verbose = FALSE)
#' @export
self_check <- function(n_rep = 200, verbose = TRUE) {
  ok <- TRUE
  chk <- function(name, cond) {
    if (verbose) cat(sprintf("  [%s] %s\n", if (isTRUE(cond)) "PASS" else "FAIL", name))
    if (!isTRUE(cond)) ok <<- FALSE
  }

  set.seed(2026)
  dat <- sim_two_arm(n_max = 100, mu_0 = 12, mu_1 = 12, accrual_rate = 5, follow_up = 6)

  # 1 & 2: total events pinned at every look.
  for (d_k in c(10L, 20L, 40L, 60L)) {
    tk <- event_time_at(dat, d_k)
    dC <- observed_data_by_time(dat$time_C, dat$arrival_C, tk)
    dE <- observed_data_by_time(dat$time_E, dat$arrival_E, tk)
    chk(sprintf("d=%d: d_C + d_E == d_k", d_k),
        (sum(dC$evt) + sum(dE$evt)) == d_k)
    chk(sprintf("d=%d: t_k is the exact calendar time of the d-th event", d_k),
        isTRUE(all.equal(tk, sort(c(dat$arrival_C + dat$time_C,
                                    dat$arrival_E + dat$time_E))[d_k])))
  }

  # 3: by_time includes everyone enrolled, and no one beyond.
  tk <- event_time_at(dat, 30L)
  dC <- observed_data_by_time(dat$time_C, dat$arrival_C, tk)
  chk("observed_data_by_time: n equals number of arrivals <= t_k",
      dC$n == sum(dat$arrival_C <= tk))
  chk("observed_data_by_time: all observed times non-negative",
      all(dC$obs >= 0))

  # 4: a = 0 gives the exact Beta form.
  pr <- make_prior(12, 0)
  pp <- post_prob(dE$obs, dE$evt, dC$obs, dC$evt, 0, 0, 0, 0)
  pp_ref <- pbeta(sum(dE$obs) / (sum(dC$obs) + sum(dE$obs)),
                  sum(dE$evt), sum(dC$evt), lower.tail = FALSE)
  chk("post_prob with a=0 matches pbeta(TTOT_E/TTOT, d_E, d_C)", isTRUE(all.equal(pp, pp_ref)))
  chk("make_prior(alpha=0) has zero rate", pr$b == 0)
  chk("make_prior(alpha=3) keeps the paper calibration",
      isTRUE(all.equal(make_prior(12, 3)$b, 12 * 2 / log(2))))

  # 5: event_time_at returns Inf when d_k exceeds the pool.
  chk("event_time_at(> pool) is Inf", is.infinite(event_time_at(dat, 10^6)))

  if (verbose) cat(sprintf("\nSELF-CHECK: %s\n", if (ok) "ALL PASSED" else "SOME FAILED"))
  invisible(ok)
}
