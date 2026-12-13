# Simulation of continuous two-level data
# Badr El Jaouhari, December 2026
# Run from the folder containing these scripts.

source("01_mice_impute_2l_glmmTMB.R")

# Settings
nsim <- 500
n_schools <- 100
n_per_school <- 50
n_imputations <- 5
n_iterations <- 5
n_workers <- 4
simulation_seed <- 2026

age_missing_rate <- 0.20
study_hours_missing_rate <- 0.25
score_missing_rate <- 0.20

true_beta_study_hours <- 1.8
true_random_intercept_sd <- 4
true_random_slope_sd <- 0.4
true_residual_sd <- 5

output_folder <- "simulation_results"
graph_folder <- file.path(output_folder, "graphs")
table_folder <- file.path(output_folder, "tables")

# Generate one dataset
sim_data <- function(n_schools, n_per_school) {
  n_total <- n_schools * n_per_school
  school_id <- rep(seq_len(n_schools), each = n_per_school)
  age <- rnorm(n_total, mean = 16, sd = 1)
  study_hours <- rnorm(n_total, mean = 5, sd = 2)
  school_intercept <- rnorm(n_schools, sd = true_random_intercept_sd)
  school_slope <- rnorm(n_schools, sd = true_random_slope_sd)

  score <- 50 + 2.5 * age + true_beta_study_hours * study_hours +
    school_intercept[school_id] +
    school_slope[school_id] * study_hours +
    rnorm(n_total, sd = true_residual_sd)

  data.frame(school_id, age, study_hours, score)
}

# Introduce MCAR missingness
add_missingness <- function(data, missingness_setting) {
  incomplete <- data
  n_total <- nrow(incomplete)

  if (missingness_setting %in% c("Predictors missing", "Both missing")) {
    incomplete[sample.int(n_total, round(age_missing_rate * n_total)), "age"] <- NA
    incomplete[sample.int(n_total, round(study_hours_missing_rate * n_total)), "study_hours"] <- NA
  }
  if (missingness_setting %in% c("Outcome missing", "Both missing")) {
    incomplete[sample.int(n_total, round(score_missing_rate * n_total)), "score"] <- NA
  }
  incomplete
}

# Set the imputation models
make_mice_setup <- function(data, imputation_method, missingness_setting) {
  method <- c(school_id = "", age = "", study_hours = "", score = "")
  predictor_matrix <- mice::make.predictorMatrix(data)
  predictor_matrix[,] <- 0

  if (missingness_setting %in% c("Predictors missing", "Both missing")) {
    method[c("age", "study_hours")] <- imputation_method
    predictor_matrix["age", c("study_hours", "score")] <- 1
    predictor_matrix["study_hours", c("age", "score")] <- 1
    predictor_matrix[c("age", "study_hours"), "school_id"] <- -2
  }
  if (missingness_setting %in% c("Outcome missing", "Both missing")) {
    method["score"] <- imputation_method
    predictor_matrix["score", "school_id"] <- -2
    predictor_matrix["score", "age"] <- 1
    predictor_matrix["score", "study_hours"] <- 2
  }

  list(method = method, predictor_matrix = predictor_matrix)
}

# Final analysis model
fit_analysis_model <- function(data) {
  if (anyNA(data)) stop("The analysis dataset still contains missing values.")
  fit <- try(
    glmmTMB::glmmTMB(
      score ~ age + study_hours + (1 + study_hours | school_id),
      data = data, family = gaussian(), REML = FALSE
    ),
    silent = TRUE
  )
  if (inherits(fit, "try-error")) {
    stop("Final glmmTMB analysis model failed to fit.")
  }
  # Keep the fit; numerical flags are recorded separately.
  fit
}

# Unadjusted ICC. An ICC fitting error does not invalidate the main analysis.
estimate_intercept_only_icc <- function(data) {
  tryCatch({
    fit <- suppressWarnings(lme4::lmer(
      score ~ 1 + (1 | school_id),
      data = data,
      REML = FALSE
    ))
    between_school_var <- as.numeric(lme4::VarCorr(fit)[["school_id"]][1, 1])
    within_school_var <- stats::sigma(fit)^2
    total_var <- between_school_var + within_school_var
    if (!is.finite(total_var) || total_var <= 0) {
      return(NA_real_)
    }
    between_school_var / total_var
  }, error = function(e) NA_real_)
}

# Average finite values only.
mean_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else mean(x)
}

# Extract coefficient estimates, intervals, and multilevel results
extract_model_results <- function(model, icc = NA_real_) {
  coefficient_table <- summary(model)$coefficients$cond
  estimate <- coefficient_table["study_hours", "Estimate"]
  standard_error <- coefficient_table["study_hours", "Std. Error"]
  residual_df <- nobs(model) - length(glmmTMB::fixef(model)$cond)
  t_critical <- qt(0.975, df = residual_df)
  lower <- estimate - t_critical * standard_error
  upper <- estimate + t_critical * standard_error

  random_matrix <- as.matrix(lme4::VarCorr(model)$cond$school_id)
  intercept_variance <- random_matrix["(Intercept)", "(Intercept)"]
  slope_variance <- random_matrix["study_hours", "study_hours"]
  intercept_slope_cov <- random_matrix["(Intercept)", "study_hours"]
  residual_sd <- sigma(model)

  flagged <- !isTRUE(model$fit$convergence == 0) || !isTRUE(model$sdr$pdHess)
  if (!all(is.finite(c(estimate, standard_error, lower, upper,
                       intercept_variance, slope_variance, intercept_slope_cov, residual_sd))) ||
      standard_error <= 0 || intercept_variance < 0 || slope_variance < 0 || residual_sd <= 0) {
    stop("Final model returned unusable estimates or standard errors.")
  }

  c(
    estimate = estimate,
    se = standard_error,
    covered = as.numeric(lower <= true_beta_study_hours &&
                           true_beta_study_hours <= upper),
    ci_width = upper - lower,
    random_intercept_sd = sqrt(intercept_variance),
    random_slope_sd = sqrt(slope_variance),
    random_intercept_slope_cov = intercept_slope_cov,
    residual_sd = residual_sd,
    icc = icc,
    df = residual_df,
    flagged = as.numeric(flagged)
  )
}

# Analyse complete data or complete cases.
fit_and_extract <- function(data) {
  model <- fit_analysis_model(data)
  extract_model_results(model, icc = estimate_intercept_only_icc(data))
}

# Multiple imputation and pooling
run_mi_analysis <- function(incomplete_data, imputation_method,
                            missingness_setting,
                            m = n_imputations, maxit = n_iterations) {
  # Time imputation, final fits and pooling.
  analysis_start <- proc.time()[["elapsed"]]
  setup <- make_mice_setup(incomplete_data, imputation_method,
                           missingness_setting)
  imputed <- mice::mice(
    incomplete_data,
    method = setup$method,
    predictorMatrix = setup$predictor_matrix,
    m = m, maxit = maxit, printFlag = FALSE, REML = FALSE
  )
  completed_data <- mice::complete(imputed, action = "all")
  model_results <- vapply(
    lapply(completed_data, function(data) {
      extract_model_results(fit_analysis_model(data))
    }),
    identity,
    FUN.VALUE = c(
      estimate = 0, se = 0, covered = 0, ci_width = 0,
      random_intercept_sd = 0, random_slope_sd = 0,
      random_intercept_slope_cov = 0, residual_sd = 0, icc = 0, df = 0,
      flagged = 0
    )
  )
  pooled <- mice::pool.scalar(
    Q = model_results["estimate", ],
    U = model_results["se", ]^2
  )
  pooled_se <- sqrt(pooled$t)
  pooled_t <- qt(0.975, df = pooled$df)
  pooled_lower <- pooled$qbar - pooled_t * pooled_se
  pooled_upper <- pooled$qbar + pooled_t * pooled_se
  if (!all(is.finite(c(pooled$qbar, pooled_se, pooled_lower, pooled_upper))) ||
      pooled_se <= 0) {
    stop("Pooling returned unusable estimates or standard errors.")
  }
  analysis_seconds <- proc.time()[["elapsed"]] - analysis_start

  # For missing age and study hours, score and school ID stay unchanged.
  pooled_icc <- if (identical(missingness_setting, "Predictors missing")) {
    estimate_intercept_only_icc(incomplete_data)
  } else {
    mean_finite(vapply(completed_data, estimate_intercept_only_icc, numeric(1)))
  }

  result <- c(
    estimate = pooled$qbar,
    se = pooled_se,
    covered = as.numeric(pooled_lower <= true_beta_study_hours &&
                           true_beta_study_hours <= pooled_upper),
    ci_width = pooled_upper - pooled_lower,
    random_intercept_sd = mean(model_results["random_intercept_sd", ]),
    random_slope_sd = mean(model_results["random_slope_sd", ]),
    random_intercept_slope_cov = mean(model_results["random_intercept_slope_cov", ]),
    residual_sd = mean(model_results["residual_sd", ]),
    icc = pooled_icc,
    df = pooled$df,
    flagged = as.numeric(any(model_results["flagged", ] == 1)),
    fmi = if (!is.null(pooled$fmi)) pooled$fmi else NA_real_
  )

  attr(result, "analysis_seconds") <- analysis_seconds
  result
}

# Record errors without substituting estimates.
run_safely <- function(code) {
  tryCatch(
    list(result = code, success = TRUE, error = NA_character_),
    error = function(e) list(
      result = c(
        estimate = NA_real_, se = NA_real_, covered = NA_real_,
        ci_width = NA_real_, random_intercept_sd = NA_real_,
        random_slope_sd = NA_real_, random_intercept_slope_cov = NA_real_,
        residual_sd = NA_real_, icc = NA_real_, df = NA_real_,
        flagged = NA_real_, fmi = NA_real_
      ),
      success = FALSE,
      error = conditionMessage(e)
    )
  )
}

# Use the same complete dataset in both settings.
missingness_settings <- c("Predictors missing", "Outcome missing")

run_one_simulation <- function(sim_id) {
  complete_data <- sim_data(n_schools, n_per_school)
  # ICC reference for this repetition.
  complete_data_icc_reference <- estimate_intercept_only_icc(complete_data)
  complete_fit <- run_safely({
    c(extract_model_results(fit_analysis_model(complete_data),
                            icc = complete_data_icc_reference),
      fmi = NA_real_)
  })
  result_rows <- list()
  row_id <- 1

  for (missingness_setting in missingness_settings) {
    incomplete_data <- add_missingness(complete_data, missingness_setting)
    complete_case_fit <- run_safely({
      cases <- incomplete_data[complete.cases(incomplete_data), , drop = FALSE]
      c(fit_and_extract(cases), fmi = NA_real_)
    })

    method_results <- list(
      "Complete data" = complete_fit,
      "Complete-case analysis" = complete_case_fit
    )
    times <- c("Complete data" = NA_real_,
               "Complete-case analysis" = NA_real_)

    # Alternate the order so neither imputation method always runs first.
    method_order <- if ((sim_id + match(missingness_setting,
                                       missingness_settings)) %% 2 == 0) {
      c("glmmTMB", "lmer")
    } else {
      c("lmer", "glmmTMB")
    }

    for (method_name in method_order) {
      method_code <- if (method_name == "glmmTMB") "2l.glmmTMB" else "2l.lmer"
      total_seconds <- system.time({
        method_results[[method_name]] <- run_safely(
          run_mi_analysis(incomplete_data, method_code, missingness_setting)
        )
      })[["elapsed"]]
      # Exclude ICC fits from the runtime of usable MI runs.
      core_seconds <- attr(method_results[[method_name]]$result, "analysis_seconds")
      times[method_name] <- if (!is.null(core_seconds) && is.finite(core_seconds)) {
        core_seconds
      } else {
        total_seconds
      }
    }

    for (method_name in names(method_results)) {
      outcome <- method_results[[method_name]]
      row <- as.data.frame(as.list(outcome$result), check.names = FALSE)
      row$sim_id <- sim_id
      row$missingness_setting <- missingness_setting
      row$method <- method_name
      row$usable <- outcome$success
      row$flagged <- as.logical(row$flagged)
      row$error <- outcome$error
      row$elapsed_seconds <- unname(times[method_name])
      row$icc_reference_complete_data <- complete_data_icc_reference
      row$icc_difference_from_complete_data <- if (
        is.finite(row$icc) && is.finite(complete_data_icc_reference)
      ) row$icc - complete_data_icc_reference else NA_real_
      result_rows[[row_id]] <- row
      row_id <- row_id + 1
    }
  }
  do.call(rbind, result_rows)
}

# Run the repetitions and save the raw results.
run_simulation <- function() {
  dir.create(table_folder, recursive = TRUE, showWarnings = FALSE)
  dir.create(graph_folder, recursive = TRUE, showWarnings = FALSE)
  cluster <- parallel::makeCluster(n_workers)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterEvalQ(cluster, {
    library(glmmTMB)
    library(mice)
    library(lme4)
    library(MASS)
  })
  parallel::clusterSetRNGStream(cluster, iseed = simulation_seed)
  parallel::clusterExport(cluster, c(
    "n_schools", "n_per_school", "n_imputations", "n_iterations",
    "missingness_settings", "age_missing_rate", "study_hours_missing_rate",
    "score_missing_rate", "true_beta_study_hours", "true_random_intercept_sd",
    "true_random_slope_sd", "true_residual_sd",
    "mice.impute.2l.glmmTMB", "sim_data", "add_missingness", "make_mice_setup",
    "fit_analysis_model", "estimate_intercept_only_icc", "mean_finite",
    "extract_model_results", "fit_and_extract", "run_mi_analysis",
    "run_safely", "run_one_simulation"
  ), envir = environment(run_one_simulation))
  results <- do.call(rbind, pbapply::pblapply(seq_len(nsim), run_one_simulation, cl = cluster))
  rownames(results) <- NULL
  results$bias <- results$estimate - true_beta_study_hours
  saveRDS(results, file.path(output_folder, "simulation_raw_results.rds"))
  write.csv(results, file.path(output_folder, "simulation_raw_results.csv"), row.names = FALSE)
  packages <- c("mice", "glmmTMB", "lme4", "MASS", "pbapply", "ggplot2")
  versions <- vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1))
  writeLines(c(R.version.string, paste(names(versions), versions), "",
               capture.output(sessionInfo())), file.path(output_folder, "sessionInfo.txt"))
  write.csv(data.frame(nsim, n_schools, n_per_school, n_imputations,
                       n_iterations, n_workers, simulation_seed),
            file.path(output_folder, "settings.csv"), row.names = FALSE)
  invisible(results)
}

# Summaries for the report. The main tables include usable flagged fits.
write_tables <- function(results) {
  groups <- split(results, interaction(results$missingness_setting, results$method, drop = TRUE))
  summarise <- function(group, keep = group$usable) {
    d <- group[which(keep), , drop = FALSE]
    data.frame(
      missingness_setting = group$missingness_setting[1],
      method = group$method[1],
      n = nrow(d),
      mean_estimate = mean_finite(d$estimate),
      bias = mean_finite(d$bias),
      coverage_percent = 100 * mean_finite(d$covered),
      ci_width = mean_finite(d$ci_width),
      random_intercept_sd = mean_finite(d$random_intercept_sd),
      random_slope_sd = mean_finite(d$random_slope_sd),
      intercept_slope_cov = mean_finite(d$random_intercept_slope_cov),
      residual_sd = mean_finite(d$residual_sd),
      icc = mean_finite(d$icc),
      mean_seconds = mean_finite(d$elapsed_seconds)
    )
  }
  method_order <- c("Complete data", "Complete-case analysis", "glmmTMB", "lmer")
  ordered <- function(d) {
    d <- d[order(match(d$missingness_setting, missingness_settings),
                 match(d$method, method_order)), , drop = FALSE]
    rownames(d) <- NULL
    d
  }
  save_table <- function(d, filename) {
    write.csv(ordered(d), file.path(table_folder, filename), row.names = FALSE)
  }
  summary <- do.call(rbind, lapply(groups, summarise))
  save_table(summary[c("missingness_setting", "method", "n", "mean_estimate",
                       "bias", "coverage_percent", "ci_width")], "table_1_statistical_performance.csv")
  save_table(summary[c("missingness_setting", "method", "n", "random_intercept_sd",
                       "intercept_slope_cov", "residual_sd", "icc")], "table_2_variance_components_and_icc.csv")
  flags <- do.call(rbind, lapply(groups, function(g) {
    passed <- g$usable & !g$flagged
    flagged <- g$usable & g$flagged
    data.frame(missingness_setting = g$missingness_setting[1], method = g$method[1],
               n_passed = sum(passed, na.rm = TRUE),
               slope_sd_passed = mean_finite(g$random_slope_sd[which(passed)]),
               n_flagged = sum(flagged, na.rm = TRUE),
               slope_sd_flagged = mean_finite(g$random_slope_sd[which(flagged)]),
               n_unusable = sum(!g$usable))
  }))
  save_table(flags, "table_3_random_slope_and_flags.csv")
  save_table(subset(summary, method %in% c("glmmTMB", "lmer"),
                    select = c(missingness_setting, method, n, mean_seconds)), "runtime.csv")

  # Sensitivity checks: exclude flagged fits and compare normal vs t intervals.
  sensitivity <- do.call(rbind, lapply(groups, function(g) {
    all <- summarise(g)
    passed <- summarise(g, g$usable & !g$flagged)
    all$fits <- "All usable fits"
    passed$fits <- "Only unflagged fits"
    normal_coverage <- function(keep) {
      d <- g[which(keep), , drop = FALSE]
      100 * mean_finite(as.numeric(abs(d$estimate - true_beta_study_hours) <= qnorm(0.975) * d$se))
    }
    all$normal_coverage_percent <- normal_coverage(g$usable)
    passed$normal_coverage_percent <- normal_coverage(g$usable & !g$flagged)
    rbind(all, passed)
  }))
  save_table(sensitivity, "sensitivity_checks.csv")
  write.csv(subset(results, !usable), file.path(table_folder, "failed_runs.csv"), row.names = FALSE)
  invisible(summary)
}

if (sys.nframe() == 0L) {
  write_tables(run_simulation())
}
