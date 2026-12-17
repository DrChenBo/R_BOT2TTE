#' Simulate two-arm exponential survival data
#'
#' Simulates arrival times and latent exponential event times for a two-arm
#' randomized trial. Administrative censoring is applied later, at the
#' calendar time of each analysis.
#'
#' @param n_max Maximum number of patients per arm (accrual cap).
#' @param mu_0,mu_1 True median survival times (months) in control and
#'   experimental arms.
#' @param accrual_rate Patients per month per arm.
#' @param follow_up Additional follow-up after the last patient (months).
#' @return A named list with arrival and latent event times for each arm.
#' @examples
#' set.seed(1)
#' str(sim_two_arm(10, 12, 18, 5, 6))
#' @export
sim_two_arm <- function(n_max, mu_0, mu_1, accrual_rate, follow_up) {
  n_tot       <- 2 * n_max
  arrival_all <- cumsum(rexp(n_tot, rate = 2 * accrual_rate))
  arm         <- sample(rep(c("C", "E"), each = n_max))

  arrival_C <- sort(arrival_all[arm == "C"])
  arrival_E <- sort(arrival_all[arm == "E"])

  t_C <- rexp(n_max, rate = log(2) / mu_0)
  t_E <- rexp(n_max, rate = log(2) / mu_1)

  list(arrival_C = arrival_C, arrival_E = arrival_E,
       time_C = t_C, time_E = t_E)
}

#' Pre-simulate trials with common random numbers
#'
#' Generates a list of independently simulated trials that can be reused for
#' both null and alternative operating-characteristic evaluations.
#'
#' @param nsim Number of trials to simulate.
#' @param ... Arguments passed to [sim_two_arm()].
#' @return A list of length `nsim`, each element from [sim_two_arm()].
#' @examples
#' set.seed(2)
#' length(sim_trials(2, 10, 12, 18, 5, 6))
#' @export
sim_trials <- function(nsim, ...) {
  lapply(seq_len(nsim), function(i) sim_two_arm(...))
}

#' Apply calendar-time censoring to one arm
#'
#' Event-driven counterpart of the original accrual-based data cut. Every
#' patient with arrival time no later than `cal_time` contributes follow-up
#' and exposure to total observed time on treatment.
#'
#' @param t Latent event times for one arm.
#' @param arrival Arrival times for that arm (sorted).
#' @param cal_time Calendar time of the analysis (months).
#' @return A list with observed times `obs`, event indicators `evt`, and the
#'   number of patients enrolled by `cal_time` (`n`).
#' @examples
#' set.seed(3)
#' dat <- sim_two_arm(10, 12, 12, 5, 6)
#' tk <- event_time_at(dat, 5)
#' observed_data_by_time(dat$time_C, dat$arrival_C, tk)
#' @export
observed_data_by_time <- function(t, arrival, cal_time) {
  enrolled <- which(arrival <= cal_time)
  if (length(enrolled) == 0L)
    return(list(obs = numeric(0), evt = numeric(0), n = 0L))
  # Compare on the calendar-time scale to avoid cancellation in the event
  # count at the trigger.
  a   <- arrival[enrolled]
  tt  <- t[enrolled]
  fu  <- pmax(cal_time - a, 0)
  obs <- pmin(tt, fu)
  evt <- as.numeric(a + tt <= cal_time + 1e-9)
  list(obs = obs, evt = evt, n = length(enrolled))
}

#' Calendar time of a specified event count
#'
#' Pools the event times of both arms and returns the calendar time of the
#' `d_k`-th event.
#'
#' @param dat A trial list from [sim_two_arm()].
#' @param d_k Event count whose calendar time is requested.
#' @return Calendar time of the `d_k`-th event, or `Inf` when fewer than `d_k`
#'   events are available in the simulated pool.
#' @examples
#' set.seed(4)
#' dat <- sim_two_arm(20, 12, 12, 5, 6)
#' event_time_at(dat, 10)
#' @export
event_time_at <- function(dat, d_k) {
  all_ev <- sort(c(dat$arrival_C + dat$time_C,
                   dat$arrival_E + dat$time_E))
  if (d_k > length(all_ev) || d_k < 1L) return(Inf)
  all_ev[d_k]
}

#' Administrative end of follow-up
#'
#' Computes the calendar time at which follow-up ends: the last patient in
#' plus the additional follow-up window.
#'
#' @param dat A trial list from [sim_two_arm()].
#' @param follow_up Additional follow-up after the last patient (months).
#' @return Calendar time of the administrative censoring cap.
#' @examples
#' set.seed(5)
#' dat <- sim_two_arm(20, 12, 12, 5, 6)
#' followup_end_time(dat, 6)
#' @export
followup_end_time <- function(dat, follow_up) {
  max(max(dat$arrival_C), max(dat$arrival_E)) + follow_up
}
