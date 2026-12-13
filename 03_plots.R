# Figures for the simulation report
library(ggplot2)

output_folder <- "simulation_results"
graph_folder <- file.path(output_folder, "graphs")
dir.create(graph_folder, recursive = TRUE, showWarnings = FALSE)
results <- readRDS(file.path(output_folder, "simulation_raw_results.rds"))
d <- subset(results, usable)
if (!nrow(d)) stop("No usable results to plot.")

methods <- c("Complete data", "Complete-case analysis", "glmmTMB", "lmer")
labels <- c("Complete data", "CCA", "MI: glmmTMB", "MI: lmer")
colours <- setNames(c("#9BBFD8", "#EAC396", "#9AC7B5", "#BFB0D5"), labels)
d$method <- factor(d$method, levels = methods, labels = labels)
d$setting <- factor(d$missingness_setting,
                    levels = c("Predictors missing", "Outcome missing"),
                    labels = c("Age and study hours missing", "Score missing"))

plot_theme <- theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        legend.position = "none")

save_plot <- function(plot, name, height = 3.8) {
  ggsave(file.path(graph_folder, name), plot, width = 10,
         height = height, dpi = 300, bg = "white")
}

# Figure 1: the fixed effect of study hours.
p <- ggplot(d, aes(method, estimate, fill = method)) +
  geom_hline(yintercept = 1.8, linetype = "dashed", colour = "#A55E65") +
  geom_boxplot(width = 0.6, alpha = 0.8, outlier.size = 0.9) +
  facet_wrap(~setting, nrow = 1) +
  scale_fill_manual(values = colours) +
  labs(x = NULL, y = "Estimated study-hours coefficient") + plot_theme +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_plot(p, "figure_1_estimate_distributions.png")

# Figure 2: time for imputation, analysis and pooling.
times <- subset(d, method %in% c("MI: glmmTMB", "MI: lmer") &
                  is.finite(elapsed_seconds))
times$method <- factor(times$method, levels = c("MI: lmer", "MI: glmmTMB"))
if (nrow(times)) {
  p <- ggplot(times, aes(elapsed_seconds, method, fill = method)) +
    geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.8) +
    geom_jitter(width = 0, height = 0.12, alpha = 0.2, size = 0.7) +
    facet_wrap(~setting, nrow = 1) + scale_fill_manual(values = colours) +
    labs(x = "Elapsed time per repetition (seconds)", y = NULL) + plot_theme
  save_plot(p, "figure_2_runtime.png", 3)
}

# Figure 3: random-intercept and residual SDs, on their original scales.
variance_data <- rbind(
  data.frame(setting = d$setting, method = d$method,
             component = "(a) Random-intercept SD", value = d$random_intercept_sd),
  data.frame(setting = d$setting, method = d$method,
             component = "(b) Residual SD", value = d$residual_sd)
)
variance_data$method <- factor(variance_data$method, levels = rev(labels))
variance_data$component <- factor(variance_data$component,
                                 levels = c("(a) Random-intercept SD", "(b) Residual SD"))
# Use separate panels so each SD has its own horizontal scale.
for (component in levels(variance_data$component)) {
  panel_data <- variance_data[variance_data$component == component, ]
  true_sd <- if (component == "(a) Random-intercept SD") 4 else 5
  panel <- ggplot(panel_data, aes(value, method, fill = method)) +
    geom_vline(xintercept = true_sd, linetype = "dashed", colour = "#A55E65") +
    geom_violin(orientation = "y", alpha = 0.75, na.rm = TRUE) +
    geom_boxplot(width = 0.14, fill = "white", outlier.shape = NA, na.rm = TRUE) +
    facet_wrap(~setting, nrow = 1) + scale_fill_manual(values = colours) +
    labs(x = if (true_sd == 4) "Estimated random-intercept SD" else "Estimated residual SD",
         y = NULL) + plot_theme
  name <- if (true_sd == 4) "figure_3a_intercept_sd.png" else "figure_3b_residual_sd.png"
  save_plot(panel, name, 3.1)
}

# Figure 4: unadjusted ICC, compared with the mean complete-data ICC.
ref <- unique(results[c("sim_id", "icc_reference_complete_data")])
icc_ref <- mean(ref$icc_reference_complete_data, na.rm = TRUE)
icc_data <- subset(d, is.finite(icc))
icc_data$method <- factor(icc_data$method, levels = rev(labels))
if (nrow(icc_data) && is.finite(icc_ref)) {
  p <- ggplot(icc_data, aes(icc, method, fill = method)) +
    geom_vline(xintercept = icc_ref, linetype = "dashed", colour = "#A55E65") +
    geom_boxplot(width = 0.5, alpha = 0.8, outlier.size = 0.9) +
    facet_wrap(~setting, nrow = 1) + scale_fill_manual(values = colours) +
    labs(x = "School-level ICC", y = NULL) + plot_theme
  save_plot(p, "figure_4_icc_recovery.png", 3.1)
}
