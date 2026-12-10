# =============================================================================
# 04_module4_survival_INTRO_MINIMAL.R
# Minimal beginner script with core plots and no separate tuning step
# =============================================================================

set.seed(2025)
OUT_DIR <- "./PrognosiX_Intro_Minimal"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

module4_lib <- Sys.getenv("ICARE_MODULE4_LIB")
if (nzchar(module4_lib)) .libPaths(c(module4_lib, .libPaths()))
library(icare)
library(mlr3)
library(mlr3proba)
library(survival)
library(survminer)
library(ggplot2)
library(caret)
library(readxl)

# Helper to print a plot and save it as a PDF
save_plot_pdf <- function(p, filename, width = 7, height = 5) {
  print(p)
  pdf(file.path(OUT_DIR, filename), width = width, height = height)
  print(p)
  dev.off()
}

# 1. Load data and keep Case samples only
EXAMPLE_XLSX <- system.file("extdata", "PMID37633276_DIA_plasmaproomic.xlsx",
                            package = "icare")
if (!nzchar(EXAMPLE_XLSX)) stop("icare example dataset is not installed")
raw_dis <- as.data.frame(read_excel(EXAMPLE_XLSX, sheet = "Table S1B"))
raw_dis <- raw_dis[!grepl("^KC", raw_dis$`Case ID`), ]

feat_cols <- c(
  "White blood cell count",
  "Lymphocytes%", "Monocytes%", "Neutrophilic granulocyte%", "Eosinophil%", "Basophil%",
  "Lymphocytes count", "Monocytes count", "Neutrophilic granulocyte count",
  "Eosinophil count", "Basophil count",
  "Red blood cell count", "Hemoglobin", "Hematocrit",
  "Mean red blood cell volume", "Mean cell hemoglobin", "Mean corpuscular hemoglobin concentration",
  "Red blood cell distribution width CV", "Red blood cell distribution width SD",
  "Platelet count", "Mean platelet volume", "PCT", "Platelet volume distribution width"
)

mat <- as.data.frame(lapply(raw_dis[, feat_cols], as.numeric))
mat$age <- as.numeric(raw_dis$`Age at diagnosis`)
mat$sex <- raw_dis$Gender
rownames(mat) <- raw_dis$`Case ID`

inf <- raw_dis[, c("Case ID", "Vital status", "Combined days to last followup or death")]
rownames(inf) <- inf$`Case ID`
inf$group  <- factor(ifelse(grepl("^HC", inf$`Case ID`), "Healthy Control", "Case"),
                     levels = c("Healthy Control", "Case"))
inf$time   <- as.numeric(inf$`Combined days to last followup or death`)
inf$status <- ifelse(inf$`Vital status` == "Dead", 1, 0)

keep_id <- rownames(inf)[inf$group == "Case"]
inf <- inf[keep_id, , drop = FALSE]
mat <- mat[keep_id, , drop = FALSE]
mat$time   <- inf$time
mat$status <- inf$status

stat_obj <- CreateStatObject(clean.data = mat, info.data = inf,
                             group_col = "group", na.action = "allow")
prog <- Stat_to_PrognosiX(stat_obj, "time", "status", na_action = "omit", min_events = 10)

# 2. Stratified 70/30 train/validation split first to avoid leakage
task_full <- surv_extract_task(prog)
train_idx <- as.vector(caret::createDataPartition(
  task_full$data()[[task_full$target_names[2]]], p = 0.7, list = FALSE
))
train_task <- task_full$clone()$filter(train_idx)
val_task   <- task_full$clone()$filter(setdiff(seq_len(task_full$nrow), train_idx))

# 3. Feature selection on training set only
feat_sel <- surv_feature_selection_multi(
  object = train_task,
  methods = c("uni_cox", "lasso", "enet"),
  p_threshold = 0.05,
  combine = "freq",
  freq_cutoff = 2,
  verbose = FALSE
)
selected_feats <- feat_sel$selected
if (!length(selected_feats))
  stop("Feature selection returned no features; check the input columns.")
train_task$select(selected_feats)
val_task$select(selected_feats)

# 4. Benchmark small-sample learners and fit the top model directly (no separate tuning)
cand_ids <- c("surv.coxph", "surv.cv_glmnet", "surv.glmboost", "surv.aorsf", "surv.ranger")
learners_list <- lapply(cand_ids, surv_get_learner, task = train_task)

rsmp_cv <- mlr3::rsmp("repeated_cv", folds = 5, repeats = 3)
bmr <- surv_run_algorithm_benchmark(train_task, learners_list, resampling = rsmp_cv)
# The benchmark already draws its plot.
ggsave(file.path(OUT_DIR, "01_algorithm_benchmark.pdf"), bmr$plot, width = 8, height = 5)

best_id <- bmr$table$learner_id[1]
best_lrn <- surv_get_learner(best_id, train_task)
best_lrn$train(train_task)

# 5. Evaluate C-index and plot validation KM curve using training median cutoff
train_cindex <- best_lrn$predict(train_task)$score(msr("surv.cindex"))
val_cindex   <- best_lrn$predict(val_task)$score(msr("surv.cindex"))
cat(sprintf("Best: %s | Train C-index: %.4f | Val C-index: %.4f\n",
            best_id, train_cindex, val_cindex))

cutoff <- median(best_lrn$predict(train_task)$crank, na.rm = TRUE)
km_val <- surv_plot_risk_km(best_lrn, val_task, "custom",
                            custom_cutoffs = cutoff, risk_table = TRUE)
save_plot_pdf(km_val, "02_val_km_median.pdf", width = 7, height = 5)

# 6. Save model
prog@best.model <- list(
  learner_id = best_id,
  learner = best_lrn,
  features = selected_feats,
  cutoff = cutoff,
  train_cols = train_task$feature_names
)
saveRDS(prog, file.path(OUT_DIR, "prog_intro_minimal.rds"))
