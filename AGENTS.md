# Repository Guidelines

## Study Scope & Outcomes
- Cohort: 2010-2017 SEER-Medicare beneficiaries ≥66 undergoing robotic or non-robotic radical prostatectomy.
- Outcomes: any urinary adverse event (UAE) plus category-specific time-to-event analyses for bladder perforation, bladder outlet obstruction, urinary incontinence, urinary fistula, spasm/cystitis/hematuria, and ureteral obstruction.
- Manuscript reference values: UAE 7.7% vs 15.3%, adjusted HR 0.50 (95% CI 0.45-0.57); confirm after any analytic change.

## Project Structure & Module Organization
- `Robotic.R` is the pipeline: loads source CSVs from `/Users/mcarlisle/Desktop/UCSF/Urology/Breyer Lab/SEER-Medicare Data/output/` (override with `SEER_OUTPUT_DIR`), sources `recode_stage_grade.R` from the same folder (override with `SEER_RECODE_PATH`), pulls in `procedure_analysis.R` from the repo root (override with `PROCEDURE_ANALYSIS_PATH`), derives comorbidities and socioeconomic covariates, and builds UAE indicators via `process_adverse_events()`.
- `Robotic.R` now also produces category-specific time-to-event summaries and Kaplan-Meier plots under `category_time_to_event_outputs/`, including 5-year and 9-year KM estimates for each UAE category and per-category KM PNGs in `category_time_to_event_outputs/km_plots/`.
- `procedure_analysis.R` exposes `run_procedure_level_analysis()` to summarize incidence and Cox models for each adverse procedure; outputs feed manuscript supplements.
- Manuscripts and figures live beside the scripts; keep raw exports and regenerated analysis outputs outside version control unless intentionally versioning manuscript-ready artifacts.

## Build, Test, and Development Commands
- `Rscript Robotic.R` rebuilds the analytic cohort, primary and category-specific survival models, the EBRT interaction outputs, category time-to-event summary tables, and KM plot exports; set `.Renviron` path overrides (e.g., `SEER_OUTPUT_DIR=/path/to/output`, `SEER_RECODE_PATH`, `PROCEDURE_ANALYSIS_PATH`) when collaborating off-device.
- With `prostate` and `filtered_adverse` in memory, run `source('procedure_analysis.R'); run_procedure_level_analysis(prostate, filtered_adverse, as.Date('2019-12-31'))` to refresh procedure tables.
- Style check using `R -q -e "lintr::lint(c('Robotic.R','procedure_analysis.R'))"` before submitting work.

## Interaction & Power Checks
- Inspect `uae_interaction_counts` for any-UAE events by `robot_assisted_rp` × `post_rp_ebrt`; review `uae_interaction_effects` and `uae_interaction_ph` plus the time-varying contrasts in `uae_timevary_effects` (expect `uae_timevary_ph` to be `NULL` because tt() terms disable `cox.zph`).
- Inspect `bladder_outlet_interaction_counts` for BNC events; `bladder_outlet_interaction_effects` and `bladder_outlet_interaction_ph` cover the constant-hazard model, while `bladder_outlet_timevary_effects` summarises the log(time) contrasts (again, `bladder_outlet_timevary_ph` will be `NULL`).
- Use `interaction_power_dataset` (BNC) or `uae_interaction_power_dataset` (any-UAE) with `powerSurvEpi::powerEpiInt()` to quantify detectable interaction sizes.

## Category Time-to-Event Outputs
- Use `category_time_to_event_outputs/uae_category_time_to_event_summary.csv` and `.html` for per-category events/N, crude incidence, 5-year KM, 9-year KM, adjusted HR, p-value, and model-type reporting.
- Per-category KM figures are saved to `category_time_to_event_outputs/km_plots/` with one PNG per UAE category.
- Sparse categories can fall back to simplified Cox models; currently this is expected for very low-event outcomes such as bladder perforation and urinary fistula.

## Coding Style & Naming Conventions
- Follow tidyverse norms: two-space indentation, pipe chains, snake_case objects (e.g., `baseline_adverse_event`, `household_income_quartile`).
- Keep patient-level frames singular (`prostate`, `adverse`); reserve `_df` or `_tbl` suffixes for derived objects and match existing naming schemes.
- Inject external resources (file roots, censor dates) via `Sys.getenv()` instead of adding new absolute paths.

## Testing & Validation Guidelines
- Place regression tests under `tests/testthat/` with synthetic cohorts to verify `process_adverse_events()` and Cox covariate sets.
- For manual QA, regenerate Table 1, the primary UAE Kaplan-Meier curve, the category-specific KM plots, and the primary aHR; log any discrepancies in the project journal.
- Verify that `category_time_to_event_outputs/uae_category_time_to_event_summary.csv` contains both 5-year and 9-year KM estimates for all six UAE categories after analytic changes.
- Require ≥10 events per treatment arm before interpreting procedure-level hazard ratios; otherwise retain the "Too Few Events" flag.

## Commit & Pull Request Guidelines
- Write imperative, scope-limited commits (`Refine bladder outlet obstruction definitions`).
- PRs should state purpose, files touched, SEER extracts used, validation evidence (commands + output location), and PHI redaction steps.
- Reference REDCap or manuscript section IDs when relevant and include sanitized tables or reproducible scripts for updated figures.

## Data Security & Configuration
- Never commit raw SEER data or patient-level PHI; rely on `.gitignore` and confirm sensitive paths remain outside the repo.
- Store credentials and paths in `.Renviron`; enforce UCSF security policies and redact cell counts <11 before sharing.
