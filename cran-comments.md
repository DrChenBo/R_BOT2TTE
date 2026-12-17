## Submission type

This is a **new submission** of package `BOP2TTE` (version 0.1.0).

## What the package does

`BOP2TTE` provides design, simulation and analysis tools for event-driven
Bayesian optimal phase II two-arm randomized trials with a time-to-event
endpoint (e.g. progression-free survival). Interim and final analyses are
triggered by the accumulated total number of events `d_k`; the analysis set at
each look consists of all patients enrolled by the corresponding calendar
time; and the futility boundary is `1 - lambda * (d / D)^gamma`. Under an
exponential / inverse-gamma model the posterior probability that the
experimental median survival is shorter than the control median is evaluated
in closed form via the beta distribution. The package supports inverse-gamma
and Jeffreys priors, simulation of operating characteristics with common
random numbers, grid search for optimal `lambda` and `gamma`, event-count
determination, and interim/final analysis reporting. The decision rule
follows Zhou et al. (2020, doi:10.1002/pst.2030); the event-driven
implementation extends their accrual-driven design.

## Relation to DTEBOP2

The two packages differ in what triggers an interim look. `DTEBOP2` is
subject-driven: analyses occur when a prespecified number of patients has been
enrolled. `BOP2TTE` is event-driven: analyses occur when a prespecified number
of events `d_k` has accumulated, and the analysis set consists of all patients
enrolled by that calendar time. They also differ in the survival model:
`DTEBOP2` models delayed treatment effects under a piecewise exponential
model, whereas `BOP2TTE` assumes one exponential distribution per arm (a
constant-hazard special case of proportional hazards). The two packages
therefore address different monitoring strategies and are not replacements
for each other.

## Test environments

* Windows 11 x64, R 4.5.3, MiKTeX-pdfTeX 4.23 (local).
* `R CMD check --as-cran --no-manual` (locale forced to `C`):
  **0 ERROR, 0 WARNING, 2 NOTE**.
  - NOTE "New submission" — expected for a first submission.
  - NOTE "unable to verify current time" — the sandbox could not verify the
    system clock; not a package issue.
* `R CMD check` with PDF manual enabled: **Status: OK**, including
  "checking PDF version of manual ... OK".

## Downstream dependencies

None. The package imports only functions from `stats`, which is part of base R.

## Other comments

Spellcheck: technical terms used in the clinical-trial literature (e.g.
 "accrual", "censoring", "futility", "interim"), the design/package names
 "BOP2", "BOP2TTE", "DTEBOP2", and "Jeffreys", and the Greek-letter parameters
 "beta", "gamma" and "lambda" are listed in `inst/WORDLIST`.
