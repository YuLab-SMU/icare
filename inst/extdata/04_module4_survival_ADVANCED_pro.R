module4_lib <- Sys.getenv("ICARE_MODULE4_LIB")
if (nzchar(module4_lib)) .libPaths(c(module4_lib, .libPaths()))
library(icare)
library(mlr3)
library(mlr3proba)
library(mlr3viz)
library(mlr3learners)
library(survival)
library(survminer)
library(ggplot2)
library(caret)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggrepel)
library(maxstat)
library(dcurves)
library(survex)

set.seed(2025)

set_output_root("./PrognosiX_Output_new/Advanced_extensions_br")

sub_dir("01_data")
sub_dir("02_feature_selection")
sub_dir("03_model_selection")
sub_dir("04_final_model")
sub_dir("05_discrimination")
sub_dir("06_calibration")
sub_dir("07_clinical_utility")
sub_dir("08_robustness")
sub_dir("09_explainability")
sub_dir("10_deployment")
sub_dir("11_reporting")

# Use show = FALSE when an icare function already draws the plot.
show_pdf <- function(p, dir_name, file, width = 8, height = 6, show = TRUE) {
  force(p)
  if (show) print(p)
  pdf(file.path(sub_dir(dir_name), file), width = width, height = height)
  on.exit(dev.off())
  print(p)
  invisible(p)
}

# =============================================================================
# 01_data  -  survival::gbsg (German Breast Cancer Study Group, 686 pts)
# status: 1 = relapse or death, 0 = censored;  rfstime in days
# =============================================================================
raw <- survival::gbsg
ids <- paste0("P", raw$pid)

mat <- data.frame(
  age    = raw$age,
  meno   = ifelse(raw$meno == 1, "post", "pre"),
  size   = raw$size,
  grade  = raw$grade,
  nodes  = raw$nodes,
  pgr    = raw$pgr,
  er     = raw$er,
  hormon = ifelse(raw$hormon == 1, "yes", "no"),
  row.names = ids
)

inf <- data.frame(
  Case_ID         = ids,
  Menopause       = mat$meno,
  Hormone_therapy = mat$hormon,
  Grade           = factor(paste0("G", raw$grade)),
  Node_group      = ifelse(raw$nodes >= 4, "nodes_4plus", "nodes_1to3"),
  row.names = ids
)
inf$group <- factor("Case", levels = c("Healthy Control", "Case"))
inf$time  <- raw$rfstime                   # days
inf$event <- as.integer(raw$status == 1)

mat$time   <- inf$time
mat$status <- inf$event

stat_obj <- CreateStatObject(clean.data = mat, info.data = inf,
                             group_col = "group", na.action = "allow")
prog <- Stat_to_PrognosiX(stat_obj, "time", "status",
                          na_action = "omit", min_events = 10, verbose = TRUE)

# ---- Dataset-specific parameters used by the common tail --------------------
subgroup_vars <- c("Menopause", "Hormone_therapy", "Grade", "Node_group")
tp_early <- 365
tp_main  <- 730
fs_p     <- 0.2
fs_top   <- 0.7
fs_freq  <- 2
app_title <- "Breast Cancer Recurrence-Free Survival Risk Predictor"
app_cite  <- "Data: survival::gbsg (German Breast Cancer Study Group)."

# =============================================================================
# Train / validation split
# =============================================================================
task_full <- surv_extract_task(prog)
train_idx <- caret::createDataPartition(task_full$data()[[task_full$target_names[2]]],
                                        p = 0.7, list = FALSE)
val_idx   <- setdiff(seq_len(task_full$nrow), train_idx)
train_task <- task_full$clone()$filter(train_idx)
val_task   <- task_full$clone()$filter(val_idx)

show_pdf(autoplot(task_full,  type = "target") + ggtitle("Full cohort"),    "01_data", "cohort_km_full.pdf",       7, 5)
show_pdf(autoplot(train_task, type = "target") + ggtitle("Training set"),   "01_data", "cohort_km_train.pdf",      7, 5)
show_pdf(autoplot(val_task,   type = "target") + ggtitle("Validation set"), "01_data", "cohort_km_validation.pdf", 7, 5)
print(surv_cohort_summary(task_full, time_unit = "days"))
write.csv(surv_cohort_summary(task_full, time_unit = "days"),
          file.path(sub_dir("01_data"), "task_full_cohort_summary.csv"), row.names = FALSE)

# =============================================================================
# 02_feature_selection  (training set only)
# =============================================================================
feat_sel <- surv_feature_selection_multi(
  object = train_task, freq_cutoff = fs_freq,
  methods = c("uni_cox", "lasso", "rf_imp", "ridge", "enet"),
  p_threshold = fs_p, top_ratio = fs_top, combine = "freq", verbose = TRUE
)
selected_feats <- feat_sel$selected
cat("Selected features:", paste(selected_feats, collapse = ", "), "\n")
write.csv(feat_sel$method_table,
          file.path(sub_dir("02_feature_selection"), "feature_selection_methods.csv"), row.names = FALSE)

consensus <- surv_plot_selection_consensus(feat_sel, palette_name = "Set3", save_plot = TRUE,
                                           save_dir = sub_dir("02_feature_selection"))
print(consensus$plot)

step <- stepwise_variable_selection(prog, direction = "both")
write.csv(data.frame(Features = step$selected_features),
          file.path(sub_dir("02_feature_selection"), "stepwise_features.csv"), row.names = FALSE)

univariate_screen <- surv_filter_features_clinical(
  object = train_task, p_threshold = 0.5, include_clinical = FALSE
)
write.csv(univariate_screen$table,
          file.path(sub_dir("02_feature_selection"), "univariate_cox_screen.csv"), row.names = FALSE)
ggsave(file.path(sub_dir("02_feature_selection"), "predictor_outcome_association.pdf"),
       univariate_screen$plot, width = 8, height = 6)

# If too few features survive, uncomment the next line to skip selection:
# selected_feats <- train_task$feature_names
train_task$select(selected_feats)
val_task$select(selected_feats)
write.csv(as.data.frame(train_task$data()), file.path(sub_dir("01_data"), "training_data.csv"),   row.names = FALSE)
write.csv(as.data.frame(val_task$data()),   file.path(sub_dir("01_data"), "validation_data.csv"), row.names = FALSE)

# =============================================================================
# 03_model_selection
# =============================================================================
cand_ids <- c("surv.coxph", "surv.cv_glmnet", "surv.glmboost", "surv.aorsf", "surv.ranger")
learners_list <- lapply(cand_ids, surv_get_learner, task = train_task)

rsmp_bench <- mlr3::rsmp("repeated_cv", folds = 5, repeats = 3)
bmr <- surv_run_algorithm_benchmark(train_task, learners_list, resampling = rsmp_bench)
show_pdf(bmr$plot, "03_model_selection", "algorithm_benchmark_boxplot.pdf", 8, 5, show = FALSE)
write.csv(bmr$table, file.path(sub_dir("03_model_selection"), "algorithm_benchmark.csv"), row.names = FALSE)

best_id <- bmr$table$learner_id[1]
cat("Best algorithm:", best_id, "\n")

rsmp_tune <- mlr3::rsmp("repeated_cv", folds = 5, repeats = 3)
tune <- surv_train_and_tune(
  object = train_task, learner_id = best_id,
  resampling = rsmp_tune, tuning_budget = 5, seed = 2025
)
best_lrn <- tune$learner

rr_post_tune <- mlr3::resample(train_task, best_lrn$clone(deep = TRUE), rsmp_tune, store_models = FALSE)
cv_cindex <- rr_post_tune$aggregate(mlr3::msr("surv.cindex"))
cat("Post-tune CV C-index:", round(cv_cindex, 4),
    "| Raw tuning best:", round(tune$cv_performance, 4), "\n")

bayes_tune <- tune_with_bayes(train_task, best_id, tuning_budget = 30)
saveRDS(bayes_tune, file.path(sub_dir("03_model_selection"), "bayes_tune.rds"))

# =============================================================================
# 04_final_model
# =============================================================================
best_lrn$predict_type <- "distr"

cut_df <- as.data.frame(train_task$data())
cut_df$risk <- best_lrn$predict(train_task)$crank
cut_res <- surv_cutpoint(cut_df, time = "time", event = "status", variables = "risk")
opt_cutoff <- cut_res$cutpoint$cutpoint

prog@best.model <- list(
  learner_id    = best_id,
  learner       = best_lrn,
  best_params   = tune$best_params,
  cv_cindex     = cv_cindex,
  features      = selected_feats,
  cutoff        = opt_cutoff,
  decision_type = "binary",
  train_cols    = train_task$feature_names
)
prog@split.data <- list(train_idx = train_idx, val_idx = val_idx)
saveRDS(prog, file.path(sub_dir("04_final_model"), "prog_obj_final.rds"))

# =============================================================================
# 05_discrimination
# =============================================================================
train_perf <- surv_evaluate_model(best_lrn, train_task,
                                  measures = list(msr("surv.cindex"), msr("surv.graf")))
val_cindex <- best_lrn$predict(val_task)$score(msr("surv.cindex"))
cat("Training C-index:", round(train_perf$surv.cindex, 4), "| Validation C-index:", round(val_cindex, 4), "\n")

perf_df <- data.frame(Dataset = c("Training", "Validation"),
                      C_index = c(train_perf$surv.cindex, val_cindex))
write.csv(perf_df, file.path(sub_dir("05_discrimination"), "performance.csv"), row.names = FALSE)
show_pdf(ggplot(perf_df, aes(Dataset, C_index, fill = Dataset)) +
           geom_col(width = 0.5) + geom_hline(yintercept = 0.5, linetype = "dashed") +
           coord_cartesian(ylim = c(0.4, 1)) + theme_bw() + theme(legend.position = "none") +
           labs(title = paste("C-index of", best_id), y = "C-index"),
         "05_discrimination", "cindex_train_vs_val.pdf", 5, 5)

# ---- Risk stratification (KM) ----
km_train <- list(
  Median     = surv_plot_risk_km(best_lrn, train_task, "median", risk_table = TRUE),
  Tertile    = surv_plot_risk_km(best_lrn, train_task, "tertile"),
  Quartile   = surv_plot_risk_km(best_lrn, train_task, "quartile"),
  P_optimize = surv_plot_risk_km(best_lrn, train_task, "p_optimize", n_boot = 100, fraction = 0.7),
  Maxstat    = surv_plot_risk_km(best_lrn, train_task, "maxstat", n_boot = 100, minprop = 0.3)
)
km_val <- lapply(km_train, function(k)
  surv_plot_risk_km(best_lrn, val_task, cutoff_method = "custom", custom_cutoffs = get_cf(k)))

for (m in names(km_train)) {
  show_pdf(km_train[[m]], "05_discrimination", paste0("km_train_", tolower(m), ".pdf"))
  show_pdf(km_val[[m]],   "05_discrimination", paste0("km_val_",   tolower(m), ".pdf"))
}

overview <- wrap_plots(lapply(names(km_train), function(m)
  wrap_plots(km_train[[m]]$plot + ggtitle(paste(m, "- Training")),
             km_val[[m]]$plot   + ggtitle(paste(m, "- Validation")), ncol = 2)), ncol = 1)
show_pdf(overview, "05_discrimination", "km_all_cutoffs_overview.pdf", 16, 30, show = FALSE)
heat_train <- surv_plot_features_heatmap(train_task, prog = prog, title = "Training set",width = 8,
                                         height = 6,
                                         save_plot = TRUE, file_name = "risk_heatmap_train.pdf")
heat_val   <- surv_plot_features_heatmap(val_task, prog = prog, title = "Validation set",width = 8,
                                         height = 6,
                                         save_plot = TRUE, file_name = "risk_heatmap_val.pdf")
print(heat_train$plot)
print(heat_val$plot)

# ---- Subgroup forest plot (subgroup_vars defined in the data block) ----
train_prog <- prog
train_prog@clean.data    <- prog@clean.data[train_idx, , drop = FALSE]
train_prog@info.data     <- prog@info.data[train_idx, , drop = FALSE]
train_prog@survival.data <- prog@survival.data[train_idx, , drop = FALSE]
forest <- surv_plot_subgroup_forest(
  best_lrn, train_task,
  subgroup_vars = subgroup_vars,
  prog = train_prog, save_plot = TRUE,
  save_dir = sub_dir("05_discrimination"), file_name = "subgroup_forest.pdf"
)
print(forest)

# ---- Time-dependent AUC ----
auc_train <- surv_plot_auc_cum_curve(list(best_lrn), train_task)
auc_val   <- surv_plot_auc_cum_curve(list(best_lrn), val_task)
show_pdf(auc_train$plot, "05_discrimination", "auc_cum_curve_train.pdf", 7, 5)
show_pdf(auc_val$plot,   "05_discrimination", "auc_cum_curve_val.pdf",   7, 5)
show_pdf(surv_plot_auc_inc_curve(best_lrn, val_task), "05_discrimination", "auc_inc_curve_val.pdf", 7, 5)
show_pdf(surv_plot_comparison_auc(best_lrn, train_task, val_task),
         "05_discrimination", "AUC_comparison.pdf", 8, 5, show = FALSE)

# ---- Comparison with a Cox reference model ----
cox_lrn <- surv_get_learner("surv.coxph", train_task)$train(train_task)
event_times <- val_task$data()[[val_task$target_names[1]]][val_task$data()[[val_task$target_names[2]]] == 1]

auc_tp <- surv_plot_auc_cum_timepoints(
  learner1 = best_lrn, learner2 = cox_lrn, object = val_task,
  labels = c(best_id, "surv.coxph"),
  save_plot = TRUE, save_dir = sub_dir("05_discrimination")
)
print(auc_tp)

cindex_cmp <- compare_models_cindex(best_lrn, cox_lrn, val_task, n_boot = 500)
print(cindex_cmp)
show_pdf(ggplot(data.frame(Model = c(best_id, "surv.coxph"),
                           C_index = c(cindex_cmp$C_index_model1, cindex_cmp$C_index_model2)),
                aes(Model, C_index, fill = Model)) +
           geom_col(width = 0.5) + coord_cartesian(ylim = c(0.4, 1)) +
           theme_bw() + theme(legend.position = "none") +
           labs(title = "C-index comparison (validation)",
                subtitle = paste("Paired bootstrap p =", signif(cindex_cmp$p.value, 3))),
         "05_discrimination", "cindex_comparison.pdf", 5, 5)

# ---- External-validation interface ----
val_data_ext <- as.data.frame(task_full$data())[val_idx, selected_feats, drop = FALSE]
val_data_ext$time   <- task_full$data()[[task_full$target_names[1]]][val_idx]
val_data_ext$status <- task_full$data()[[task_full$target_names[2]]][val_idx]
val_res <- surv_predict_on_validation(best_lrn, val_data_ext, train_task)
cat("Validation C-index (raw data frame):", round(val_res$prediction$score(msr("surv.cindex")), 4), "\n")

# =============================================================================
# 06_calibration
# =============================================================================
show_pdf(surv_plot_calibration(best_lrn, train_task),                      "06_calibration", "calibration_train.pdf")
show_pdf(surv_plot_calibration(best_lrn, val_task),                        "06_calibration", "calibration_val.pdf")
show_pdf(surv_plot_calibration(best_lrn, val_task, time_point = tp_early), "06_calibration", "calibration_val_early.pdf")
show_pdf(surv_plot_comparison_calibration(best_lrn, train_task, val_task),
         "06_calibration", "calibration_comparison.pdf")

cal <- surv_calibration_metrics(best_lrn, val_task, n_bins = 10)
print(cal$metrics)
write.csv(data.frame(CITL = cal$CITL, Intercept = cal$calibration_intercept,
                     Slope = cal$calibration_slope, ICI = cal$ICI, E50 = cal$E50,
                     E90 = cal$E90, Emax = cal$Emax,
                     Mean_Predicted = cal$expected_event_risk,
                     Observed = cal$observed_event_risk, N = cal$n),
          file.path(sub_dir("06_calibration"), "calibration_metrics.csv"), row.names = FALSE)
write.csv(cal$calibration_data, file.path(sub_dir("06_calibration"), "grouped_calibration.csv"), row.names = FALSE)

# =============================================================================
# 07_clinical_utility
# =============================================================================
dca <- plot_dca_survival(list("Finalmodel" = best_lrn), val_task,
                         eval_time = round(quantile(event_times, 0.5), 0),
                         clin_range = c(0.05, 0.5), print_stats = TRUE)
show_pdf(dca$plot, "07_clinical_utility", "dca_plot.pdf", 7, 5)
write.csv(dca$table, file.path(sub_dir("07_clinical_utility"), "dca_table.csv"), row.names = FALSE)

show_pdf(plot_clinical_impact(best_lrn, val_task, time_point = tp_main, n_boot = 100),
         "07_clinical_utility", "clinical_impact.pdf", 8, 5, show = FALSE)
nom <- surv_generate_nomogram(train_task,
                              selected_features = head(selected_feats, 6),
                              time_points = c(365, 1095, 1825),
                              time_unit = "days")

# =============================================================================
# 08_robustness
# =============================================================================
stab <- surv_analyze_feature_stability(train_task, "time", "status", n_repeat = 20, alpha = 1)
cat("Stability index:", round(stab$stability_index, 4), "\n")
show_pdf(stab$plot, "08_robustness", "stability_plot.pdf", show = FALSE)
write.csv(stab$frequencies, file.path(sub_dir("08_robustness"), "stability_frequencies.csv"), row.names = FALSE)

abl <- surv_analyze_feature_ablation(train_task, best_id, selected_feats)
show_pdf(abl$plot, "08_robustness", "ablation_plot.pdf", show = FALSE)
write.csv(abl$results, file.path(sub_dir("08_robustness"), "ablation_results.csv"), row.names = FALSE)

sens_n <- surv_analyze_model_sensitivity(train_task, best_id, analysis_type = "sample_size")
sens_c <- surv_analyze_model_sensitivity(train_task, best_id, analysis_type = "censoring")
show_pdf(sens_n$plot, "08_robustness", "sensitivity_sample.pdf", 8, 5, show = FALSE)
show_pdf(sens_c$plot, "08_robustness", "sensitivity_censor.pdf", 8, 5, show = FALSE)
write.csv(sens_n$results, file.path(sub_dir("08_robustness"), "sensitivity_sample.csv"), row.names = FALSE)
write.csv(sens_c$results, file.path(sub_dir("08_robustness"), "sensitivity_censor.csv"), row.names = FALSE)

# Single event type in this dataset, so competing risks is off by default.
run_cr <- FALSE
if (run_cr) {
  fg <- run_competing_risks(prog, cause = 1, tuning_budget = 20)
  saveRDS(fg, file.path(sub_dir("08_robustness"), "competing_risks.rds"))
  print(surv_plot_cif(fg, save_plot = TRUE, save_dir = sub_dir("08_robustness")))
  print(surv_plot_cr_forest(fg, save_plot = TRUE, save_dir = sub_dir("08_robustness")))
}

# =============================================================================
# 09_explainability
# =============================================================================
n_top <- min(6, length(selected_feats))
shap <- surv_explain_shap(best_lrn, val_task, type = "global",
                          n_explain = min(100, val_task$nrow), n_background = 10, n_timepoints = 10,
                          n_top_features = n_top, verbose = TRUE)
show_pdf(shap$plots$bar_plot,  "09_explainability", "shap_global_bar.pdf")
show_pdf(shap$plots$line_plot, "09_explainability", "shap_global_line.pdf")
write.csv(shap$shap_long, file.path(sub_dir("09_explainability"), "shap_values_global.csv"), row.names = FALSE)

for (m in c("beeswarm", "violin")) {
  show_pdf(surv_plot_shap_beeswarm(shap, top_n = n_top, method = m, title = "Global SurvSHAP (validation set)"),
           "09_explainability", paste0("shap_", m, ".pdf"), 9, 6, show = m != "beeswarm")
}

# =============================================================================
# 10_deployment
# =============================================================================
prog@subgroup.risk <- list(benchmark_table = bmr$table, stability = stab, ablation = abl,
                           validation = list(cindex = val_cindex, n = val_task$nrow))
saveRDS(prog, file.path(sub_dir("04_final_model"), "prog_obj_final.rds"))

manager <- New_Prog_Manager(prog)
saveRDS(manager, file.path(sub_dir("10_deployment"), "prog_manager.rds"))

use_app_theme_grey()
set_prog_app_text(title = app_title, citation_text = app_cite)
set_prog_app_theme(
  primary_color = "#2c7fb8", background_color = "#f0f4f8", sidebar_color = "#e9ecef",
  box_background = "#ffffff", label_color = "#2c7fb8",
  run_button_gradient_start = "#2c7fb8", run_button_gradient_end = "#1d4e6e",
  risk_high_color = "#d9534f", risk_medium_color = "#f0ad4e", risk_low_color = "#5cb85c",
  table_header_color = "#2c7fb8", font_family = "Arial, sans-serif", font_size_base = 14
)

if (interactive()) {
  launch_prog_deploy_app(
    manager,
    var_dict = data.frame(Feature = selected_feats,
                          Description = paste("Predictor", seq_along(selected_feats)),
                          Units = "--"),
    project_info = list(abstract = paste("Prognostic model trained on", train_task$nrow, "patients."),
                        citation = app_cite)
  )
}

# =============================================================================
# 011_reporting
# =============================================================================
write.csv(data.frame(best_model = best_id, cv_cindex_train = cv_cindex,
                     cindex_validation = val_cindex, optimal_cutoff = opt_cutoff,
                     n_train = train_task$nrow, n_validation = val_task$nrow,
                     n_features = length(selected_feats)),
          file.path(sub_dir("11_reporting"), "summary.csv"), row.names = FALSE)
writeLines(c(paste("Best model:", best_id),
             paste("CV C-index (training):", round(cv_cindex, 4)),
             paste("Validation C-index:", round(val_cindex, 4)),
             paste("Optimal cutoff:", round(opt_cutoff, 4)),
             paste("Selected features:", paste(selected_feats, collapse = ", "))),
           file.path(sub_dir("11_reporting"), "summary.txt"))
capture.output(sessionInfo(), file = file.path(sub_dir("11_reporting"), "sessionInfo.txt"))
