# Repository Guidelines

## Study Scope & Outcomes
- Cohort: 2010-2017 SEER-Medicare beneficiaries ≥66 undergoing robotic or non-robotic radical prostatectomy.
- Outcomes: any urinary adverse event (UAE) plus category hazards (bladder outlet obstruction, incontinence, fistula, spasm/cystitis/hematuria, ureteral obstruction).
- Manuscript reference values: UAE 7.7% vs 15.3%, adjusted HR 0.50 (95% CI 0.45-0.57); confirm after any analytic change.

## Project Structure & Module Organization
- `Robotic.R` is the pipeline: loads source CSVs from `/Users/mcarlisle/Desktop/UCSF/Urology/SEER/output`, sources `analysis/recode_stage_grade.R`, derives comorbidities and socioeconomic covariates, and builds UAE indicators via `process_adverse_events()`.
- `procedure_analysis.R` exposes `run_procedure_level_analysis()` to summarize incidence and Cox models for each adverse procedure; outputs feed manuscript supplements.
- Manuscripts and figures live beside the scripts; keep raw exports outside version control to prevent PHI exposure.

## Build, Test, and Development Commands
- `Rscript Robotic.R` rebuilds the analytic cohort, survival models, and gtsummary tables; set `.Renviron` path overrides when collaborating off-device.
- With `prostate` and `filtered_adverse` in memory, run `source('procedure_analysis.R'); run_procedure_level_analysis(prostate, filtered_adverse, as.Date('2019-12-31'))` to refresh procedure tables.
- Style check using `R -q -e "lintr::lint(c('Robotic.R','procedure_analysis.R'))"` before submitting work.

## Coding Style & Naming Conventions
- Follow tidyverse norms: two-space indentation, pipe chains, snake_case objects (e.g., `baseline_adverse_event`, `household_income_quartile`).
- Keep patient-level frames singular (`prostate`, `adverse`); reserve `_df` or `_tbl` suffixes for derived objects and match existing naming schemes.
- Inject external resources (file roots, censor dates) via `Sys.getenv()` instead of adding new absolute paths.

## Testing & Validation Guidelines
- Place regression tests under `tests/testthat/` with synthetic cohorts to verify `process_adverse_events()` and Cox covariate sets.
- For manual QA, regenerate Table 1, Kaplan-Meier curves, and the primary aHR; log any discrepancies in the project journal.
- Require ≥10 events per treatment arm before interpreting procedure-level hazard ratios; otherwise retain the "Too Few Events" flag.

## Commit & Pull Request Guidelines
- Write imperative, scope-limited commits (`Refine bladder outlet obstruction definitions`).
- PRs should state purpose, files touched, SEER extracts used, validation evidence (commands + output location), and PHI redaction steps.
- Reference REDCap or manuscript section IDs when relevant and include sanitized tables or reproducible scripts for updated figures.

## Data Security & Configuration
- Never commit raw SEER data or patient-level PHI; rely on `.gitignore` and confirm sensitive paths remain outside the repo.
- Store credentials and paths in `.Renviron`; enforce UCSF security policies and redact cell counts <11 before sharing.
