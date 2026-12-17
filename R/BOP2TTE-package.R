#' @title BOP2TTE: Event-Driven Bayesian Optimal Phase II Designs
#'
#' @description
#' Design, simulate and analyze two-arm randomized phase II trials with a
#' time-to-event endpoint under the event-driven BOP2 framework. Interim and
#' final looks are triggered by accumulated events, and the analysis set at
#' each look contains every patient enrolled by that calendar time.
#'
#' @details
#' The posterior probability is computed with the closed-form beta expression
#' reported by Zhou et al. (2020) <doi:10.1002/pst.2030>. The event-driven
#' extension changes the trigger from accrued patients to events, the analysis
#' set from the first `n_k` patients to all patients enrolled by `t_k`, and the
#' boundary from `1 - lambda * (n_k/N)^gamma` to
#' `1 - lambda * (d_k/D)^gamma`.
#'
#' @docType package
#' @name BOP2TTE-package
#' @keywords internal
"_PACKAGE"

#' @importFrom stats pbeta qnorm quantile rexp rgamma
NULL
