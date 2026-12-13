# glmmTMB-based imputation for continuous multilevel data

Badr El Jaouhari — Utrecht University, December 2026

This project examines whether glmmTMB can be used to fit the imputation models in mice. I adapted the existing two-level imputation method, `2l.lmer`, and compared the two implementations on simulated continuous data. The simulation includes students nested within schools, with random intercepts and random slopes for study hours.

## Running the simulation

Open this folder in RStudio and set it as the working directory. Install the packages if needed:

```r
install.packages(c("mice", "glmmTMB", "lme4", "MASS", "pbapply", "ggplot2"))
source("run_all.R")
```

The settings are at the top of `02_simulation_study.R`: 500 repetitions, 100 schools, 50 students per school, five imputations, five FCS iterations, four workers and seed 2026. For a small trial run, use a separate copy of the folder:

```r
source("02_simulation_study.R")
nsim <- 2
n_workers <- 2
write_tables(run_simulation())
source("03_plots.R")
```

## Simulation design

There are two MCAR settings. In the first, 20% of age values and 25% of study-hours values are missing. In the second, 20% of scores are missing. Age and study hours are generated independently of school. The school-level random effects enter the score model.

Both MI methods are compared with complete-case analysis and a complete-data benchmark. The main coefficient of interest is the effect of study hours on score, with a generating value of 1.8. The simulation also examines confidence-interval coverage and width, variance components, the unadjusted ICC and runtime.

## Files

- `01_mice_impute_2l_glmmTMB.R`: the imputation function, adapted from the mice package's `2l.lmer` implementation.
- `02_simulation_study.R`: data generation, missingness, imputation, final models, pooling and tables.
- `03_plots.R`: figures from the simulation output. Figure 3 is saved as two panels.
- `run_all.R`: runs the main simulation and figures.

Results are written to `simulation_results/`. The folder contains raw repetition-level results, tables, plots, sensitivity checks, settings and the software versions used for the new run.

## Version note

This version of the scripts was prepared after the report. The original archived script stopped when a final fit failed the optimizer or Hessian check. This version records those flags and retains fits with finite, usable estimates and standard errors. It reports the numbers of passed, flagged and unusable repetitions separately. An MI repetition is flagged if any of its final analysis fits fails a check. The flags do not measure convergence of the FCS chains.

The sensitivity table compares all usable fits with unflagged fits and includes an additional normal-critical-value interval comparison. This is a new sensitivity check, not a reconstruction of the original sensitivity outputs.

The parameter-drawing approach is based on the original function, with small changes to formula construction, matrix subsetting and error handling. The plotting code follows the measures and figure order of the final report.

The original script, raw output and session information for the exact run reported in the PDF were not available together. The revised scripts have been reviewed statically but have not yet been executed in R or verified to reproduce the numerical results in the report. The previous repository version remains available in the commit history.

## Source of the imputation algorithm

The function is an adaptation of `mice.impute.2l.lmer` from the mice package (van Buuren & Groothuis-Oudshoorn, 2011), with model fitting and parameter extraction changed to glmmTMB.

Original implementation: https://github.com/amices/mice/blob/master/R/mice.impute.2l.lmer.R. See the upstream package for authorship and licence terms.
