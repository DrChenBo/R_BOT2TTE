# BOP2TTE

Event-driven Bayesian optimal phase II designs for two-arm randomized trials
with a time-to-event endpoint.

The package implements the exponential survival model of Zhou et al. (2020)
(a constant-hazard special case of the proportional-hazards family) with
event-triggered interim looks: analyses occur when a prespecified number
of events has accumulated, all patients enrolled by the corresponding calendar
time contribute follow-up, and the futility boundary is
`1 - lambda * (d/D)^gamma`. It supports informative inverse-gamma and Jeffreys
priors, operating-characteristic simulation with common random numbers,
optimal `(lambda, gamma)` grid search, event-count determination, and interim
or final analysis.

## Installation

```r
# install.packages("BOP2TTE")
library(BOP2TTE)
```

## Quick start

```r
set.seed(2026)
design <- design_two_stage_event(
  mu_0 = 12, mu_1 = 18, accrual_rate = 5, follow_up = 6,
  nsim = 200, n_mc = 500, verbose = FALSE
)
print_design_event(design, mu_0 = 12, mu_1 = 18, alpha = 0.1, beta = 0.2)

self_check(verbose = FALSE)
```

The full paper-scale simulation is intentionally kept out of examples and
tests so that `R CMD check` remains fast.
