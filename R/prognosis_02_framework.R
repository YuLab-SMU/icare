#' Extract Survival Task from PrognosiX or TaskSurv Object
#'
#' This helper function extracts or returns a \code{TaskSurv} object from either
#' a \code{PrognosiX} S4 object or a \code{TaskSurv} object. It serves as a
#' unified interface for downstream functions that require a survival task.
#'
#' @param object An object of class \code{PrognosiX} or \code{TaskSurv}.
#'   If \code{PrognosiX}, the function extracts the survival data, time column,
#'   and event column to create a \code{TaskSurv} object.
#'
#' @details
#' When \code{object} is already a \code{TaskSurv}, this function also performs
#' a defensive sanity check on \code{object$row_roles$use}. Row indices produced
#' by functions such as \code{caret::createDataPartition(..., list = FALSE)} are
#' returned as a single-column matrix rather than a plain integer vector. If such
#' a matrix is passed directly to \code{TaskSurv$filter()}, mlr3's internal
#' resampling machinery silently misnames its row-id column (e.g.
#' \code{row_id.Resample1} instead of \code{row_id}), which later surfaces as an
#' opaque \code{"column not found: [row_id]"} error deep inside
#' \code{mlr3::Resampling$instantiate()}. To prevent this, \code{surv_extract_task}
#' coerces any matrix-typed \code{row_roles$use} back to a plain integer vector
#' before returning the task, so all downstream benchmarking, tuning, and
#' evaluation functions receive a well-formed task.
#'
#' @return A \code{\link[mlr3proba]{TaskSurv}} object with sanitized row roles.
#'
#' @seealso \code{\link{surv_create_surv_task}} for creating tasks from data frames
#' @export
#'
#' @examples
#' \dontrun{
#' veteran <- survival::veteran
#' # The label lives in info.data; the feature frames hold features only.
#' veteran_feats <- subset(veteran, select = -status)
#' stat <- CreateStatObject(raw.data = veteran_feats, clean.data = veteran_feats,
#'                          info.data = data.frame(status = veteran$status,
#'                                                 row.names = rownames(veteran)),
#'                          group_col = "status", na.action = "allow")
#' prog <- Stat_to_PrognosiX(stat, "time", "status", na_action = "omit",
#'                           min_events = 10, verbose = FALSE)
#'
#' # From a PrognosiX object:
#' task <- surv_extract_task(prog)
#' task$nrow
#'
#' # Directly from a data frame:
#' task2 <- surv_create_surv_task(veteran, time_col = "time", event_col = "status")
#' task2$nrow
#' }
surv_extract_task <- function(object) {
  .check_prognosis_packages()
  if (inherits(object, 'PrognosiX')) {
    data <- object@survival.data
    time_col <- object@time_col
    event_col <- object@status_col
    return(surv_create_surv_task(data, time_col, event_col))
  } else if (inherits(object, 'TaskSurv')) {
    if (is.matrix(object$row_roles$use)) {
      object$row_roles$use <- as.integer(as.vector(object$row_roles$use))
    }
    return(object)
  }
  stop('Input must be a PrognosiX object or TaskSurv')
}


# ==============================================================================

#' Available Survival Learners
#'
#' A character vector of all survival learner IDs currently available in the
#' \code{mlr3} environment. This is generated at package load time by filtering
#' \code{mlr3::mlr_learners$keys()} for learners with the \code{"surv."} prefix.
#'
#' @format A character vector of learner IDs, e.g., \code{"surv.coxph"},
#'   \code{"surv.ranger"}, etc. Returns an empty vector if \code{mlr3} is not installed.
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("mlr3", quietly = TRUE)) {
#'   head(surv_keys, 5)}
#' }
surv_keys <- if (requireNamespace("mlr3", quietly = TRUE)) {
  mlr3::mlr_learners$keys()[grep("^surv\\.", mlr3::mlr_learners$keys())]
} else {
  character(0)
}

#' Hyper-parameter search space for a survival learner
#'
#' Parameter names, types, levels and bounds were checked against each learner's own
#' \code{ParamSet}. Leaf-size ranges scale with the sample size of \code{object}.
#'
#' @param learner_id Character; mlr3 learner id.
#' @param object Optional \code{TaskSurv} or \code{PrognosiX} used to scale ranges.
#' @return A \code{paradox::ParamSet} (empty if the learner needs no tuning).
#' @export
surv_get_search_space <- function(learner_id, object = NULL) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  .check_prognosis_packages()
  defs <- .surv_space_defs(learner_id, object)
  if (!is.null(defs)) return(do.call(paradox::ps, defs))
  message(sprintf("[-] Info: No predefined space for '%s', returning empty ParamSet.", learner_id))
  paradox::ps()
}



#' Get Recommended Tuning Configuration
#'
#' Provides a recommended tuning strategy (tuner and terminator) based on the
#' complexity of the specified survival learner. Complex models (e.g., random
#' forests, XGBoost) default to random search, while simpler models use grid search.
#'
#' @param learner_id A character string specifying the learner ID (e.g., \code{"surv.coxph"}).
#' @param tuning_budget An integer specifying the number of evaluations allowed
#'   during tuning. Default is \code{50}.
#' @return A list 
#' @details
#' The function distinguishes between complex learners (requiring more
#' sophisticated tuning strategies) and simple learners:
#' \itemize{
#'   \item \strong{Complex learners}: \code{surv.ranger}, \code{surv.xgboost.*},
#'     \code{surv.gbm}, \code{surv.cforest} -> random search with budget.
#'   \item \strong{Simple learners}: For learners with parameters, grid search
#'     with adaptive resolution based on the number of parameters.
#'   \item \strong{No-tuning learners}: \code{surv.kaplan}, \code{surv.nelson}
#'     -> returns \code{NULL} for both components.
#' }
#'
#' @examples
#' \dontrun{
#' # Get tuning config for random forest
#' config <- surv_get_tuning_config("surv.ranger", tuning_budget = 100)
#' print(config$tuner$id)
#' 
#' # For Cox PH (simple learner)
#' config_cox <- surv_get_tuning_config("surv.coxph")
#' print(config_cox$tuner$id)
#' }
#'
#' @seealso \code{\link{surv_get_search_space}} for available search spaces
#' @export
surv_get_tuning_config <- function(learner_id, tuning_budget = 50) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  .check_prognosis_packages()
  tnr <- mlr3tuning::tnr
  trm <- bbotk::trm
  # Select appropriate tuning strategy based on algorithm characteristics
  complex_learners <- c("surv.ranger", "surv.xgboost", "surv.gbm", "surv.cforest")
  
  if (learner_id %in% complex_learners) {
    # Complex models use random search or Bayesian optimization
    tuner <- mlr3tuning::tnr("random_search")
    terminator <- mlr3tuning::trm("evals", n_evals = tuning_budget)
  } else {
    # Simple models use grid search
    search_space <- surv_get_search_space(learner_id)
    n_params <- length(search_space$params)
    
    if (n_params == 0) {
      tuner <- NULL
      terminator <- NULL
    } else {
      resolution <- ceiling(tuning_budget^(1/n_params))
      tuner <- mlr3tuning::tnr("grid_search", resolution = resolution)
      terminator <- mlr3tuning::trm("evals", n_evals = tuning_budget)
    }
  }
  
  list(tuner = tuner, terminator = terminator)
}

# ==============================================================================
# 2. Data Processing Module
# ==============================================================================

#' Create a Survival Analysis Task
#'
#' Creates a \code{TaskSurv} object from a data frame for use with \code{mlr3proba}
#' survival analysis workflows. The function automatically coerces the data to
#' \code{data.table} for optimized performance.
#'
#' @param data A data frame containing the dataset with survival time and event
#'   status columns.
#' @param time_col A character string specifying the name of the column containing
#'   survival times.
#' @param event_col A character string specifying the name of the column containing
#'   event status (typically 1 for event, 0 for censored).
#' @param id A character string specifying the task identifier. Default is
#'   \code{"survival_task"}.
#'
#' @return A \code{\link[mlr3proba]{TaskSurv}} object ready for use with
#'   \code{mlr3} survival learners.
#'
#' @examples
#' \dontrun{
#' library(survival)
#' data("veteran", package = "survival")
#' 
#' task <- surv_create_surv_task(
#'   data = veteran,
#'   time_col = "time",
#'   event_col = "status",
#'   id = "veteran_task"
#' )
#' print(task)
#' }
#'
#' @seealso \code{\link{surv_extract_task}} for extracting tasks from other objects
#' @export
surv_create_surv_task <- function(data, time_col, event_col, id = "survival_task") {
  .check_prognosis_packages()
  # Coerce to data.table for optimized performance in mlr3
  data <- as.data.table(data)
  task <- mlr3proba::TaskSurv$new(
    id = id,
    backend = data,
    time = time_col,
    event = event_col
  )
  # Ensure backend is preserved when the task is saved/loaded
  return(task)
}
# ==============================================================================
# 3. Model Training & Tuning Module
# ==============================================================================

#' Construct a survival learner ready for the generic pipeline
#'
#' Probes the installed mlr3 stack, stops with a clear message for learners that are
#' missing, need manual parameters (\code{blocks}) or are unregistered, applies
#' learner-specific defaults (e.g. \code{gamma} for \code{surv.svm},
#' \code{s = "lambda.min"} for \code{surv.cv_glmnet}, \code{standardize = TRUE} for
#' \code{surv.penalized}) and wraps the learner in a graph when it needs factor
#' encoding or feature scaling.
#'
#' @param learner_id Character; an mlr3 survival learner id such as \code{"surv.coxph"}.
#' @param task A \code{TaskSurv}; used to detect factor features.
#' @return An mlr3 \code{Learner} (a \code{GraphLearner} if preprocessing is needed) with
#'   \code{predict_type} set to \code{"distr"} when available, otherwise \code{"crank"}.
#' @export
surv_get_learner <- function(learner_id, task) {
  .require_pkgs(c("mlr3", "mlr3pipelines", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  
  pr <- .surv_probe_learner(learner_id)
  if (!pr$registered) {
    stop(sprintf(
      "Learner '%s' is not registered. Install it with mlr3extralearners::install_learners('%s').",
      learner_id, learner_id), call. = FALSE)
  }
  if (length(pr$missing_pkgs)) {
    stop(sprintf(
      "Learner '%s' needs package(s) not installed: %s. Try mlr3extralearners::install_learners('%s').",
      learner_id, paste(pr$missing_pkgs, collapse = ", "), learner_id), call. = FALSE)
  }
  if (identical(learner_id, "surv.blockforest") && length(pr$required_params)) {
    stop("Learner 'surv.blockforest' needs feature blocks. Define them once, e.g.\n",
         "  options(icare.block_rules = c(Block1 = 'regex1', Block2 = 'regex2'))\n",
         "(regular expressions on feature names, first match wins, unmatched features ",
         "form block 'Other').", call. = FALSE)
  }
  if (length(pr$required_params)) {
    stop(sprintf(
      "Learner '%s' has required parameter(s) (%s) that cannot be filled automatically; it is not supported by the generic pipeline. Build it manually with mlr3::lrn() if you need it.",
      learner_id, paste(pr$required_params, collapse = ", ")), call. = FALSE)
  }
  
  lrn_obj <- mlr3::lrn(learner_id)
  
  # Fixed, learner-specific defaults
  if (identical(learner_id, "surv.penalized")) {
    lrn_obj$param_set$values$standardize <- TRUE
    # default lambda1 = lambda2 = 0 means NO penalty (identical to coxph); use a mild L1 default
    lrn_obj$param_set$values$lambda1 <- 1
  }
  # surv.svm: `gamma` has NO default and the learner forwards it as gamma.mu, so
  # survivalsvm stops with "gamma.mu can not be NULL" unless it is set explicitly.
  if (identical(learner_id, "surv.svm")) {
    lrn_obj$param_set$values$type  <- "regression"
    lrn_obj$param_set$values$gamma <- 0.1
  }
  # surv.blockforest: blocks (e.g. biological modalities) come from
  # options(icare.block_rules), a named character vector of regular expressions on
  # feature names (first match wins; unmatched features form block "Other"). The
  # indices refer to the columns of THIS task, so they are rebuilt for every task
  # (every CV fold and every feature subset).
  if (identical(learner_id, "surv.blockforest")) {
    rules <- getOption("icare.block_rules")
    feats <- task$feature_names
    blk   <- rep("Other", length(feats))
    for (b in rev(names(rules))) blk[grepl(rules[[b]], feats, ignore.case = TRUE)] <- b
    blk <- factor(blk, levels = unique(blk))
    if (nlevels(blk) < 2L) {
      stop(sprintf(paste0("surv.blockforest needs >= 2 feature blocks, but the %d feature(s) ",
                          "of this task all fall in block '%s'. Adjust options(icare.block_rules)."),
                   length(feats), levels(blk)[1L]), call. = FALSE)
    }
    lrn_obj$param_set$values$blocks <- unname(split(seq_along(feats), blk))
  }
  # cv_glmnet predicts with s = "lambda.1se" by default, which on small cohorts often keeps
  # NO coefficient (null model -> constant risk -> C-index exactly 0.5). Use lambda.min.
  if (identical(learner_id, "surv.cv_glmnet")) lrn_obj$param_set$values$s <- "lambda.min"
  
  # Decide the predict type from the INNER learner, before any wrapping: a GraphLearner
  # advertises every survival predict type even when the inner learner (e.g. surv.svm)
  # only supports crank/response, so asking it for "distr" would be rejected.
  pt <- if ("distr" %in% lrn_obj$predict_types) "distr" else "crank"
  lrn_obj$predict_type <- pt
  
  reg <- .surv_learner_registry()
  needs_scale <- isTRUE(reg$scale[reg$id == learner_id])
  
  task_ftypes <- task$feature_types$type
  unsupported_factors <-
    ("factor" %in% task_ftypes || "character" %in% task_ftypes) &&
    !("factor" %in% lrn_obj$feature_types)
  
  if (needs_scale || unsupported_factors) {
    steps <- list()
    if (needs_scale) steps <- c(steps, list(mlr3pipelines::po("scale")))
    if (unsupported_factors) steps <- c(steps, list(mlr3pipelines::po("encode", method = "treatment")))
    graph <- Reduce(function(a, b) mlr3pipelines::`%>>%`(a, b), c(steps, list(lrn_obj)))
    lrn_obj <- mlr3::as_learner(graph)
    if (!identical(lrn_obj$predict_type, pt)) lrn_obj$predict_type <- pt
  }
  lrn_obj
}

#' Tune and train a survival learner
#'
#' Random-search tuning with repeated cross-validation. Works for plain learners and for
#' graph-wrapped learners (parameter names are prefixed automatically). The returned
#' \code{cv_performance} is the tuning optimum and therefore optimistic.
#'
#' @param object \code{TaskSurv} or \code{PrognosiX}.
#' @param learner_id Character; mlr3 learner id.
#' @param search_space Optional \code{ParamSet}; default \code{surv_get_search_space()}.
#' @param resampling Optional mlr3 resampling; default repeated 5-fold CV.
#' @param measure Optional mlr3 measure; default \code{surv.cindex}.
#' @param tuning_budget Number of random-search evaluations.
#' @param tuner Optional mlr3tuning tuner; default random search.
#' @param seed Random seed.
#' @param repeats Repeats of the default 5-fold CV.
#' @return A list: \code{learner}, \code{best_params}, \code{tuning_result},\code{tuning_optimum}, \code{cv_performance}.
#' @export
surv_train_and_tune <- function(object,
                                learner_id,
                                search_space = NULL,
                                resampling = NULL,
                                measure = NULL,
                                tuning_budget = 50,
                                tuner = NULL,
                                seed = 123,
                                repeats = 3) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  .check_prognosis_packages()
  
  task <- surv_extract_task(object)
  
  # Validate survival outcome
  task_data <- as.data.frame(task$data())
  
  time <- task_data[[task$target_names[1L]]]
  status <- task_data[[task$target_names[2L]]]
  
  if (length(time) != length(status)) {
    stop("Survival time and status lengths do not match.", call. = FALSE)
  }
  
  if (anyNA(time) || any(!is.finite(time)) || any(time < 0)) {
    stop("Survival time contains missing, non-finite, or negative values.",
         call. = FALSE)
  }
  
  if (anyNA(status) || !all(status %in% c(0, 1))) {
    stop("Survival status must contain only 0 and 1 without missing values.",
         call. = FALSE)
  }
  
  n_events <- sum(status == 1L)
  
  if (n_events == 0L) {
    stop("No observed events. Survival model training is not meaningful.",
         call. = FALSE)
  }
  
  if (n_events < 5L) {
    warning(
      sprintf("Only %d observed events. Model fitting and tuning may be unstable.",
              n_events),
      call. = FALSE
    )
  }
 
  set.seed(seed)
  
  learner <- surv_get_learner(learner_id, task)   # clear errors for unusable learners
  prefix  <- .graph_learner_prefix(learner)       # "" for plain learners
  
  if (is.null(search_space)) {
    defs <- .surv_space_defs(learner_id, task)
    if (is.null(defs)) defs <- list()
    if (length(defs) && nzchar(prefix)) names(defs) <- paste0(prefix, names(defs))
    search_space <- do.call(paradox::ps, defs)
  } else if (nzchar(prefix) && length(search_space$ids())) {
    search_space <- .prefix_paramset(search_space, prefix)
  }
  if (length(search_space$ids()) && nzchar(prefix)) {
    message("[Tune] GraphLearner detected. Param names prefixed: ",
            paste(search_space$ids(), collapse = ", "))
  }
  
  if (length(search_space$ids()) == 0L) {
    message(sprintf("[-] Learner '%s' requires no tuning. Training directly...", learner_id))
    learner$train(task)
    return(list(learner = learner, best_params = list(),
                tuning_result = NULL, tuning_optimum = NA_real_,cv_performance = NA_real_))
  }
  
  # Validate AFTER prefixing: every tuned name must exist in the (graph) learner
  bad <- setdiff(search_space$ids(), learner$param_set$ids())
  if (length(bad)) {
    stop(sprintf("Search space for '%s' uses parameter(s) the learner does not have: %s",
                 learner_id, paste(bad, collapse = ", ")), call. = FALSE)
  }
  
  if (is.null(resampling)) resampling <- mlr3::rsmp("repeated_cv", folds = 5, repeats = repeats)
  if (is.null(measure))    measure    <- mlr3::msr("surv.cindex")
  if (is.null(tuner))      tuner      <- mlr3tuning::tnr("random_search")
  terminator <- mlr3tuning::trm("evals", n_evals = tuning_budget)
  
  instance <- mlr3tuning::TuningInstanceSingleCrit$new(
    task = task, learner = learner, resampling = resampling, measure = measure,
    search_space = search_space, terminator = terminator)
  
  message(sprintf("[*] Starting tuning for learner '%s' (Budget: %d evals)...",
                  learner_id, tuning_budget))
  tuner$optimize(instance)
  
  learner$param_set$values <- instance$result_learner_param_vals
  learner$train(task)
  
  list(learner = learner,
       best_params = instance$result_learner_param_vals,
       tuning_result = instance$result,
       tuning_optimum = instance$result_y[[1]],   
       cv_performance = instance$result_y[[1]])   
}
# ==============================================================================
# 4. Model Evaluation Module
# ==============================================================================

#' Evaluate Model Performance on a Survival Task
#'
#' Evaluates a trained survival learner on a given task using specified measures.
#' The function automatically selects appropriate measures based on the learner's
#' \code{predict_type}.
#'
#' @param learner A trained \code{\link[mlr3]{Learner}} object.
#' @param object A \code{TaskSurv} or \code{PrognosiX} object. The function
#'   extracts the task using \code{surv_extract_task()}.
#' @param measures A list of \code{\link[mlr3]{Measure}} objects. If \code{NULL},
#'   automatically selects:
#'   \itemize{
#'     \item \code{surv.cindex} (always included)
#'     \item \code{surv.graf} if learner supports \code{"distr"} predictions
#'   }
#'
#' @return A data frame with one row containing the performance metrics for each
#'   requested measure.
#'
#' @examples
#' \dontrun{
#' library(mlr3proba)
#' library(survival)
#' 
#' data("veteran", package = "survival")
#' task <- surv_create_surv_task(veteran, "time", "status")
#' learner <- lrn("surv.coxph")$train(task)
#' 
#' # Auto-select measures
#' perf <- surv_evaluate_model(learner, task)
#' print(perf)
#' 
#' # Custom measures
#' perf_custom <- surv_evaluate_model(
#'   learner, task,
#'   measures = list(msr("surv.cindex"), msr("surv.logloss"))
#' )
#' }
#'
#' @seealso \code{\link{surv_train_and_tune}}, \code{\link{surv_benchmark_learners}}
#' @export
surv_evaluate_model <- function(learner, object, measures = NULL) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  msr <- mlr3::msr
  task <- surv_extract_task(object)
  
  # Smart measure selection based on learner capabilities
  if (is.null(measures)) {
    if (learner$predict_type == "distr") {
      measures <- list(mlr3::msr("surv.cindex"), mlr3::msr("surv.graf")) # C-index & Brier Score
    } else {
      measures <- list(mlr3::msr("surv.cindex")) # Fallback to C-index only
    }
  }
  
  # Generate predictions on the task (Note: usually done on test data)
  predictions <- learner$predict(task)
  
  # Calculate scores safely
  scores <- sapply(measures, function(m) {
    tryCatch({
      predictions$score(m)
    }, error = function(e) {
      NA_real_
    })
  })
  
  # Format results
  names(scores) <- sapply(measures, function(m) m$id)
  as.data.frame(t(scores))
}

# ==============================================================================
# 5. Batch Benchmark Module
# ==============================================================================

#' Batch Train and Benchmark Multiple Learners with CV Performance
#'
#' Trains and evaluates multiple survival learners using cross-validation.
#' Optionally performs hyperparameter tuning for each learner before benchmarking.
#'
#' @param object A \code{TaskSurv} or \code{PrognosiX} object.
#' @param learner_ids A character vector of learner IDs (e.g., \code{c("surv.coxph", "surv.ranger")}).
#' @param tune A logical value. Should hyperparameter tuning be performed?
#'   Default is \code{TRUE}.
#' @param resampling A \code{\link[mlr3]{Resampling}} strategy. If \code{NULL},
#'   defaults to 5-fold cross-validation.
#' @param measures A list of evaluation measures. If \code{NULL}, uses
#'   \code{surv.cindex} for CV and training evaluation.
#' @param tuning_budget An integer specifying the number of tuning evaluations
#'   when \code{tune = TRUE}. Default is \code{50}.
#'
#' @return A list where each element corresponds to a learner and contains:
#'   \describe{
#'     \item{learner}{The trained learner object.}
#'     \item{best_params}{A list of best hyperparameter values (if tuning was performed).}
#'     \item{cv_performance}{A numeric cross-validated C-index.}
#'     \item{performance}{A data frame of training set metrics.}
#'   }
#' @examples
#' \dontrun{
#' library(mlr3proba)
#' library(survival)
#' 
#' data("veteran", package = "survival")
#' veteran$celltype <- as.factor(veteran$celltype)
#' task <- surv_create_surv_task(veteran, "time", "status", "veteran_task")
#' 
#' # Without tuning (fast)
#' results <- surv_benchmark_learners(
#'   object = task,
#'   learner_ids = c("surv.coxph", "surv.ranger"),
#'   tune = FALSE
#' )
#' 
#' # With tuning (slower)
#' \dontrun{
#' results_tuned <- surv_benchmark_learners(
#'   object = task,
#'   learner_ids = c("surv.coxph", "surv.ranger"),
#'   tune = TRUE,
#'   tuning_budget = 20
#' )
#' }
#' }
#'
#' @seealso \code{\link{surv_summarize_benchmark}} for summarizing results
#' @export
surv_benchmark_learners <- function(object,
                                    learner_ids,
                                    tune = TRUE,
                                    resampling = NULL,
                                    measures = NULL,
                                    tuning_budget = 50) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  rsmp <- mlr3::rsmp
  msr <- mlr3::msr
  resample <- mlr3::resample
  task <- surv_extract_task(object)
  
  # Default resampling: 5-fold CV
  if (is.null(resampling)) {
    resampling <- mlr3::rsmp("cv", folds = 5)
  }
  
  # Default measure for tuning and CV
  if (is.null(measures)) {
    measures <- list(mlr3::msr("surv.cindex"))
  }
  cv_measure <- measures[[1]]   # Use first measure for CV
  
  results <- list()
  
  for (learner_id in learner_ids) {
    message(sprintf("\n========== Processing Learner: %s ==========", learner_id))
    
    learner_result <- tryCatch({
      if (tune) {
        # Tuning workflow (includes CV performance from tuning)
        tune_res <- surv_train_and_tune(
          object = task,
          learner_id = learner_id,
          resampling = resampling,
          measure = cv_measure,
          tuning_budget = tuning_budget
        )
        learner     <- tune_res$learner
        best_params <- tune_res$best_params
        cv_perf     <- NA_real_                 
        tuning_opt <- if (is.null(tune_res$tuning_optimum)) NA_real_ else tune_res$tuning_optimum
      } else {
        # No tuning: use a FRESH clone for CV (the trained learner must not be
        # reused for CV, as it has already seen all data -- that would invalidate
        # the CV estimate).
        learner_for_cv <- surv_get_learner(learner_id, task)
        rr <- mlr3::resample(task, learner_for_cv, resampling, store_models = FALSE)
        cv_perf <- rr$aggregate(cv_measure)
        # Now train the final model on the full dataset for downstream use
        learner <- surv_get_learner(learner_id, task)
        learner$train(task)
        best_params <- list()
        tuning_opt <- NA_real_
      }
      
      # Training set (apparent) performance
      train_perf <- surv_evaluate_model(learner, task, measures)
      
      list(
        learner = learner,
        tuning_optimum = tuning_opt,
        best_params = best_params,
        cv_performance = cv_perf,
        performance = train_perf
      )
    }, error = function(e) {
      message(sprintf("[X] [%s] Failed: %s", learner_id, e$message))
      NULL
    })
    
    if (!is.null(learner_result)) {
      results[[learner_id]] <- learner_result
      message(sprintf("[OK] [%s] Completed (cv_score = %s, tuning optimum = %s)",
                                    learner_id,
                                    if (is.na(cv_perf)) "n/a" else sprintf("%.4f", cv_perf),
                                    if (is.na(tuning_opt)) "n/a" else sprintf("%.4f", tuning_opt))
      )
    }
  }
  
  return(results)
}


#' Summarize Benchmark Results into a Performance Leaderboard
#'
#' Converts the results returned by `surv_benchmark_learners()` into a
#' consolidated leaderboard for comparing survival prediction learners.
#' The results include cross-validation performance, tuning information,
#' and additional performance metrics when available.
#'
#' Learners are ranked by their cross-validated performance score
#' (`cv_score`) in descending order, with missing scores placed last.
#' The function does not perform model fitting, hyperparameter tuning,
#' or additional performance evaluation.
#'
#' @param benchmark_results A named list returned by
#'   `surv_benchmark_learners()`, where each element contains the results
#'   for a learner, including cross-validation performance and,
#'   optionally, tuning and other performance information.
#'
#' @return A data frame containing one row per learner, with the following
#'   columns when available:
#'   \describe{
#'     \item{learner}{Learner identifier.}
#'     \item{cv_score}{Cross-validated performance score used for ranking,
#'       typically Harrell's C-index for survival prediction.}
#'     \item{tuning_optimum}{Optimal tuning objective value, if available.}
#'     \item{Other columns}{Additional performance metrics extracted from
#'       the learner-specific benchmark results.}
#'   }
#'   Results are sorted by `cv_score` in descending order, with missing
#'   values placed at the end.
#'
#' @details
#' The leaderboard summarizes existing benchmark results without
#' recalculating performance metrics. The interpretation of `cv_score`
#' depends on the evaluation procedure used by
#' `surv_benchmark_learners()`.
#'
#' @examples
#' \dontrun{
#' library(mlr3proba)
#' library(survival)
#'
#' data("veteran", package = "survival")
#' task <- surv_create_surv_task(veteran, "time", "status")
#'
#' results <- surv_benchmark_learners(
#'   object = task,
#'   learner_ids = c("surv.coxph", "surv.ranger"),
#'   tune = FALSE
#' )
#'
#' leaderboard <- surv_summarize_benchmark(results)
#' print(leaderboard)
#' }
#'
#' @seealso
#' [surv_benchmark_learners()]
#'
#' @export
surv_summarize_benchmark <- function(benchmark_results) {
  perf_list <- lapply(names(benchmark_results), function(learner_id) {
    res <- benchmark_results[[learner_id]]
    if (!is.null(res)) {
      # Extract cv_score (if missing, use training C-index as fallback)
      cv_score <- if (!is.null(res$cv_performance) && !is.na(res$cv_performance)) {
        res$cv_performance
      } else {
        NA_real_                                  
      }
      df <- data.frame(
        learner        = learner_id,
        cv_score       = cv_score,
        tuning_optimum = if (is.null(res$tuning_optimum)) NA_real_ else res$tuning_optimum,
        stringsAsFactors = FALSE
      )
      cbind(df, res$performance)
      
    }
  })
  perf_df <- as.data.frame(data.table::rbindlist(perf_list, fill = TRUE))
  if ("tuning_optimum" %in% names(perf_df) && all(is.na(perf_df$tuning_optimum))) {
    perf_df$tuning_optimum <- NULL     # no tuning was run: drop the empty column
  }
  if (nrow(perf_df) > 0 && "cv_score" %in% colnames(perf_df)) {
    perf_df <- perf_df[order(-perf_df$cv_score, na.last = TRUE), ]
  }
  return(perf_df)
}

# ==============================================================================
# 6. Utility Functions Module
# ==============================================================================

#' List Available Survival Learners
#'
#' Returns a character vector of all survival analysis learner IDs currently
#' available in the \code{mlr3} environment.
#'
#' @return A character vector of learner IDs with the \code{"surv."} prefix.
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("mlr3", quietly = TRUE)) {
#'   available <- surv_list_available_learners()
#'   print(head(available, 10))
#' surv_list_available_learners()
#' list_surv_feature_methods()
#' print_surv_feature_methods()
#' }
#' }
#'
#' @seealso \code{\link{surv_keys}} for the global list of survival learners
#' @export
surv_list_available_learners <- function() {
  surv_learners <- mlr_learners$keys()[grep("^surv\\.", mlr_learners$keys())]
  return(surv_learners)
}


# ==============================================================================
# 7. Advanced Visualization & Interpretability Module
# ==============================================================================
#' Plot Risk Stratification Kaplan-Meier Curve
#'
#' Generates Kaplan-Meier curves stratified by risk groups based on a model's
#' predicted risk scores or a clinical variable. Supports multiple cutoff
#' determination methods.
#'
#' @param learner A trained mlr3 learner (must support \code{"crank"} predictions
#'   if \code{group_col} is \code{NULL}).
#' @param object A \code{PrognosiX} or \code{TaskSurv} object.
#' @param cutoff_method Method for determining cutoffs:
#'   \itemize{
#'     \item \code{"median"}: split at median (binary).
#'     \item \code{"tertile"}: tertiles (3 groups).
#'     \item \code{"quartile"}: quartiles (4 groups).
#'     \item \code{"p_optimize"}: bootstrap resampling to find cutoff that
#'       minimises log‑rank p‑value (repeatedly, then take median).
#'       \strong{Warning:} This is exploratory; the resulting p‑value is
#'       over‐optimistic and must be validated in an independent set.
#'     \item \code{"maxstat"}: use \code{maxstat::maxstat.test()} to find
#'       the cutoff that maximises the log‑rank statistic (Hothorn & Lausen, 2003).
#'       Supports \code{n_boot} resampling to obtain a stable cutoff.
#'       \strong{Warning:} Same overfitting caveat as \code{p_optimize}.
#'     \item \code{"custom"}: user‐supplied cutoffs.
#'   }
#' @param custom_cutoffs Numeric vector for custom method.
#' @param n_boot Number of bootstrap samples for \code{"p_optimize"} and
#'   \code{"maxstat"}. Default 100.
#' @param fraction Subsample fraction for \code{"p_optimize"} (default 0.7).
#' @param minprop Minimum proportion of observations per group for
#'   \code{"maxstat"} (default 0.3).
#' @param conf_int Logical; draw confidence bands.
#' @param risk_table Logical; show risk table below plot.
#' @param palette_name Wes Anderson palette name.
#' @param show_cutoff Logical; show cutoff values in subtitle.
#' @param title Custom plot title.
#' @param group_col Optional character; name of a clinical variable in
#'   \code{info.data} to use instead of risk scores.
#' @return A \code{ggsurvplot} object (with cutoffs stored as attribute).
#' @export
surv_plot_risk_km <- function(learner, object,
                              cutoff_method = c("median", "tertile", "quartile",
                                                "p_optimize", "maxstat", "custom"),
                              custom_cutoffs = NULL,
                              n_boot = 100,
                              fraction = 0.7,
                              minprop = 0.3,
                              conf_int = FALSE,
                              risk_table = FALSE,
                              palette_name = "AsteroidCity1",
                              show_cutoff = TRUE,
                              title = NULL,
                              group_col = NULL) {
  .require_pkgs(c("maxstat", "survminer", "survival"))
  
  cutoff_method <- match.arg(cutoff_method)
  
  # ---- 1. Extract survival data and optional grouping variable ----
  if (inherits(object, "PrognosiX")) {
    surv_df <- as.data.frame(object@survival.data)
    info_df <- as.data.frame(object@info.data)
    if (!is.null(group_col) && group_col %in% colnames(info_df)) {
      common <- intersect(rownames(surv_df), rownames(info_df))
      if (length(common) == 0) stop("No matching rows between survival.data and info.data.")
      surv_df <- surv_df[common, , drop = FALSE]
      info_df <- info_df[common, , drop = FALSE]
      surv_df[[group_col]] <- info_df[[group_col]]
    }
    task <- surv_extract_task(object)
  } else if (inherits(object, "TaskSurv")) {
    surv_df <- as.data.frame(object$data())
    task <- object
  } else {
    stop("object must be a PrognosiX or TaskSurv.")
  }
  
  # ---- 2. Determine strata ----
  if (!is.null(group_col) && group_col %in% colnames(surv_df)) {
    strata_var <- surv_df[[group_col]]
    lp <- NULL
  } else {
    if (!("crank" %in% learner$predict_types)) learner$predict_type <- "crank"
    lp <- learner$predict(task)$crank
    if (length(unique(lp)) < 2) stop("All risk scores are identical.")
    strata_var <- NULL
  }
  
  # ---- 3. Determine cutoffs ----
  if (!is.null(strata_var)) {
    if (is.factor(strata_var)) {
      cutoffs_used <- levels(strata_var)
    } else {
      cutoffs_used <- sort(unique(strata_var))
    }
    surv_df$risk_group <- factor(strata_var)
  } else {
    # Use risk scores to define groups
    if (cutoff_method == "custom") {
      if (is.null(custom_cutoffs)) stop("custom_cutoffs required.")
      cutoffs_used <- sort(custom_cutoffs)
    } else if (cutoff_method %in% c("median", "tertile", "quartile")) {
      # Simple quantile-based methods
      if (cutoff_method == "median") {
        cutoffs_used <- median(lp, na.rm = TRUE)
      } else if (cutoff_method == "tertile") {
        q <- quantile(lp, probs = c(1/3, 2/3), na.rm = TRUE)
        if (length(unique(q)) < 2) { warning("Tertile cutoffs not unique, using median."); cutoffs_used <- median(lp) } else cutoffs_used <- as.numeric(q)
      } else if (cutoff_method == "quartile") {
        q <- quantile(lp, probs = c(1/4, 2/4, 3/4), na.rm = TRUE)
        if (length(unique(q)) < 3) { warning("Quartile cutoffs not unique, using median."); cutoffs_used <- median(lp) } else cutoffs_used <- as.numeric(q)
      }
    } else if (cutoff_method == "p_optimize") {
      # ---- p_optimize: bootstrap minimising log-rank p ----
      message("p_optimize: Bootstrap resampling to find cutoff that minimises log-rank p-value.")
      message("   This is an exploratory method; the resulting p-value is over-optimistic.")
      message("   Do not report the p-value from this split as confirmatory.")
      if (n_boot < 10) n_boot <- 10
      n_samples <- length(lp)
      sample_size <- max(10, floor(n_samples * fraction))
      boot_cutoffs <- numeric(n_boot)
      for (i in seq_len(n_boot)) {
        idx <- sample(seq_len(n_samples), size = sample_size, replace = TRUE)
        boot_lp <- lp[idx]
        boot_time <- surv_df$time[idx]
        boot_status <- surv_df$status[idx]
        unique_cuts <- sort(unique(boot_lp))
        if (length(unique_cuts) < 3) {
          boot_cutoffs[i] <- median(boot_lp, na.rm = TRUE)
          next
        }
        # Exclude extreme values to ensure both groups have events
        inner_cuts <- unique_cuts[-c(1, length(unique_cuts))]
        if (length(inner_cuts) < 1) {
          boot_cutoffs[i] <- median(boot_lp, na.rm = TRUE)
          next
        }
        p_vals <- sapply(inner_cuts, function(cut) {
          grp <- ifelse(boot_lp > cut, "High", "Low")
          if (length(unique(grp)) < 2) return(NA)
          tab <- table(grp, boot_status)
          if (any(tab < 2)) return(NA)
          fit <- tryCatch(survival::survdiff(survival::Surv(boot_time, boot_status) ~ grp),
                          error = function(e) NULL)
          if (is.null(fit)) return(NA)
          pchisq(fit$chisq, length(fit$n) - 1, lower.tail = FALSE)
        })
        valid <- !is.na(p_vals)
        if (sum(valid) == 0) {
          boot_cutoffs[i] <- median(boot_lp, na.rm = TRUE)
        } else {
          best_idx <- which.min(p_vals[valid])
          boot_cutoffs[i] <- inner_cuts[valid][best_idx]
        }
      }
      cutoffs_used <- median(boot_cutoffs, na.rm = TRUE)
      message(sprintf("   Final cutoff (median of %d bootstraps): %.4f", n_boot, cutoffs_used))
      
    } else if (cutoff_method == "maxstat") {
      # ---- maxstat: use maxstat::maxstat.test ----
      if (!requireNamespace("maxstat", quietly = TRUE)) {
        stop("Package 'maxstat' is required for cutoff_method = 'maxstat'.")
      }
      message("maxstat: Using maximally selected rank statistics (Hothorn & Lausen, 2003).")
      message("   This method finds the cutoff that maximises the log-rank statistic.")
      message("   The resulting cutoff is data-driven and must be validated externally.")
      if (n_boot < 10) n_boot <- 10
      # We'll run maxstat on bootstrap samples and take median cutoff
      n_samples <- length(lp)
      boot_cutoffs <- numeric(n_boot)
      for (i in seq_len(n_boot)) {
        idx <- sample(seq_len(n_samples), size = n_samples, replace = TRUE)
        boot_lp <- lp[idx]
        boot_time <- surv_df$time[idx]
        boot_status <- surv_df$status[idx]
        # Fit maxstat
        ms <- tryCatch(
          maxstat::maxstat.test(
            survival::Surv(boot_time, boot_status) ~ boot_lp,
            data = data.frame(boot_lp, boot_time, boot_status),
            smethod = "LogRank",
            minprop = minprop
          ),
          error = function(e) NULL
        )
        if (is.null(ms) || is.na(ms$estimate)) {
          boot_cutoffs[i] <- median(boot_lp, na.rm = TRUE)
        } else {
          boot_cutoffs[i] <- ms$estimate
        }
      }
      cutoffs_used <- median(boot_cutoffs, na.rm = TRUE)
      message(sprintf("   Final cutoff (median of %d bootstraps): %.4f", n_boot, cutoffs_used))
    }
    
    # Assign risk groups
    surv_df$risk_group <- .assign_risk_groups(lp, cutoffs_used)
  }
  
  # ---- 4. Fit KM curves ----
  fit <- survival::survfit(survival::Surv(time, status) ~ risk_group, data = surv_df)
  
  # ---- 5. Plot ----
  n_groups <- length(unique(surv_df$risk_group))
  cols <- .get_palette(palette_name, n_groups)
  
  if (is.null(title)) title <- if (is.null(group_col)) "Risk Stratification" else paste("KM by", group_col)
  
  p <- survminer::ggsurvplot(
    fit, data = surv_df,
    pval = (n_groups > 1), pval.method = (n_groups > 1),
    conf.int = conf_int, risk.table = risk_table,
    title = title,
    subtitle = if (show_cutoff && !is.null(cutoffs_used)) paste("Cutoffs:", paste(round(cutoffs_used, 3), collapse = ", ")) else "",
    palette = cols,
    ggtheme = ggprism::theme_prism() + ggplot2::theme(legend.title = ggplot2::element_blank()),
    legend = "right"
  )
  
  attr(p, "cutoffs_used") <- cutoffs_used
  return(p)
}

# Internal helper for risk group assignment (used by above)
.assign_risk_groups <- function(lp, cutoffs) {
  cutoffs <- sort(cutoffs)
  n_cuts <- length(cutoffs)
  if (n_cuts == 1) {
    factor(ifelse(lp > cutoffs, "High Risk", "Low Risk"),
           levels = c("Low Risk", "High Risk"))
  } else if (n_cuts == 2) {
    cut(lp, breaks = c(-Inf, cutoffs[1], cutoffs[2], Inf),
        labels = c("Low Risk", "Medium Risk", "High Risk"))
  } else {
    labels <- c("Low Risk", paste("Risk Group", 2:(n_cuts)), "High Risk")
    if (length(labels) != n_cuts + 1) 
      labels <- paste("Group", 1:(n_cuts+1))
    cut(lp, breaks = c(-Inf, cutoffs, Inf), labels = labels)
  }
}


#' Extract Cutoffs from a Risk Stratification Plot
#'
#' Retrieves the cutoffs used to create risk groups in a Kaplan-Meier plot
#' generated by \code{surv_plot_risk_km}.
#'
#' @param km_plot A \code{ggsurvplot} object returned by \code{\link{surv_plot_risk_km}}.
#'
#' @return A numeric vector of cutoffs used in the plot, or \code{NULL} if not available.
#'
#' @examples
#' \dontrun{
#' library(mlr3proba)
#' library(survival)
#' 
#' data("veteran", package = "survival")
#' task <- surv_create_surv_task(veteran, "time", "status")
#' learner <- lrn("surv.coxph")$train(task)
#' 
#' p <- surv_plot_risk_km(learner, task, cutoff_method = "median")
#' cutoffs <- get_cf(p)
#' print(cutoffs)
#' }
#'
#' @seealso \code{\link{surv_plot_risk_km}}
#' @export
get_cf <- function(km_plot) {
  attr(km_plot, "cutoffs_used")
}


#' Generate Clinical Nomogram for Survival Model (with PH test)
#'
#' Creates a nomogram for predicting survival probabilities at specified time
#' points. Automatically selects time points from observed event quantiles if
#' the user-provided ones fail. Also performs a proportional hazards assumption
#' test using \code{cox.zph} and prints the result.
#'
#' @param object A \code{TaskSurv} or \code{PrognosiX} object.
#' @param selected_features Character vector of feature names to include.
#'   If \code{NULL}, uses the top 5 features from the task.
#' @param time_points Numeric vector of time points; if \code{NULL} or if
#'   the model fails at these points, falls back to quantiles of event times.
#' @param time_unit Optional label for the x‑axis (e.g., "days", "months").
#'
#' @return A \code{nomogram} object (invisibly) and prints the nomogram plot,
#'   or \code{NULL} if the model cannot be fitted.
#' @export
surv_generate_nomogram <- function(object,
                                   selected_features = NULL,
                                   time_points = NULL,
                                   time_unit = NULL) {
  .require_pkgs(c("rms", "survival"))
  
  if (!requireNamespace("rms", quietly = TRUE)) {
    stop("Package 'rms' is required for nomogram generation.")
  }
  
  task <- surv_extract_task(object)
  data <- as.data.frame(task$data())
  
  # ---- 1. Select features ----
  if (is.null(selected_features)) {
    selected_features <- head(task$feature_names, 5)
  }
  selected_features <- intersect(selected_features, colnames(data))
  if (length(selected_features) == 0) {
    stop("No valid features selected.")
  }
  
  # ---- 2. Prepare time points ----
  event_times <- data[[task$target_names[1]]][data[[task$target_names[2]]] == 1]
  if (length(event_times) < 2) {
    stop("Fewer than 2 event times; cannot estimate survival curve.")
  }
  
  if (!is.null(time_points)) {
    time_points <- time_points[time_points >= min(event_times) & time_points <= max(event_times)]
    if (length(time_points) < 2) {
      warning("User-provided time points outside event range or insufficient. Falling back to quantiles.")
      time_points <- NULL
    }
  }
  
  if (is.null(time_points)) {
    probs <- c(0.25, 0.5, 0.75)
    time_points <- round(quantile(event_times, probs = probs, na.rm = TRUE), 0)
    time_points <- unique(time_points)
    if (length(time_points) < 2) {
      time_points <- unique(c(min(event_times), median(event_times), max(event_times)))
    }
    message(sprintf("Using automatically selected time points: %s",
                    paste(time_points, collapse = ", ")))
  }
  
  # ---- 3. Fit Cox model with rms ----
  dd <- rms::datadist(data)
  old_dd <- options()$datadist
  on.exit(options(datadist = old_dd), add = TRUE)
  options(datadist = dd)
  
  formula_str <- paste("survival::Surv(", task$target_names[1], ", ",
                       task$target_names[2], ") ~ ",
                       paste(selected_features, collapse = " + "))
  
  fit <- tryCatch({
    rms::cph(as.formula(formula_str),
             data = data, x = TRUE, y = TRUE, surv = TRUE)
  }, error = function(e) {
    warning("cph model fitting failed: ", e$message)
    return(NULL)
  })
  
  if (is.null(fit)) {
    message("Nomogram generation aborted due to model fitting error.")
    return(NULL)
  }
  
  # ---- 4. Proportional Hazards Assumption Test ----
  if (requireNamespace("survival", quietly = TRUE)) {
    ph_test <- tryCatch(
      survival::cox.zph(fit),
      error = function(e) {
        warning("cox.zph failed: ", e$message)
        return(NULL)
      }
    )
    if (!is.null(ph_test)) {
      cat("\n========== Proportional Hazards Assumption Test ==========\n")
      print(ph_test)
      cat("  If any p-value < 0.05, the PH assumption may be violated.\n")
      cat("  Consider including time-dependent covariates or stratification.\n")
      cat("===========================================================\n\n")
    }
  }
  
  # ---- 5. Create survival function and nomogram ----
  surv_obj <- rms::Survival(fit)
  
  surv_funcs <- lapply(time_points, function(t) {
    function(x) surv_obj(t, x)
  })
  
  if (is.null(time_unit)) {
    funlabel <- paste0(time_points, " Survival")
  } else {
    unit_label <- paste0(toupper(substring(time_unit, 1, 1)),
                         substring(time_unit, 2))
    funlabel <- paste0(time_points, "-", unit_label, " Survival")
  }
  
  nom <- tryCatch({
    rms::nomogram(fit,
                  fun = surv_funcs,
                  funlabel = funlabel,
                  lp = FALSE)
  }, error = function(e) {
    if (grepl("approx", e$message, fixed = TRUE)) {
      warning("Interpolation error in nomogram. This often means the survival ",
              "curve has only one distinct value at the chosen time points. ",
              "Try different time points or reduce the number of features.")
    } else {
      warning("Nomogram creation failed: ", e$message)
    }
    return(NULL)
  })
  
  if (is.null(nom)) {
    return(NULL)
  }
  
  plot(nom)
  return(invisible(nom))
}

#' SurvSHAP(t) Explanations for Survival Models -- Production Version
#'
#' Computes time-dependent SurvSHAP(t) explanations for survival predictions.
#' Supports both local (individual patient) and global (population-level)
#' interpretations using Kernel SHAP.
#'
#' @param learner A trained \code{mlr3} \code{LearnerSurv} object.
#' @param task A \code{TaskSurv} object.
#' @param type A character string specifying the explanation type. Must be one of
#'   \code{"local"} (explain specific patients) or \code{"global"} (population-level
#'   importance averaged over many patients).
#' @param n_explain An integer specifying the number of observations to explain.
#'   For \code{type = "local"}: number of patients to explain. For
#'   \code{type = "global"}: number of observations to aggregate over.
#'   Default is \code{NULL} (auto-set to 20 for local, 50 for global).
#' @param n_background An integer specifying the background data size for Kernel SHAP.
#'   Default is \code{50L}.
#' @param n_timepoints An integer specifying how many evaluation time points to use.
#'   If \code{NULL}, uses all available time points. Default is \code{NULL}.
#' @param n_top_features An integer specifying the top features to show in plots.
#'   Default is \code{6L}.
#' @param bar_color A character string specifying the hex color for bar plots.
#'   Default is \code{"#2980b9"}.
#' @param seed An integer seed for reproducibility. Default is \code{123L}.
#' @param verbose A logical value. Print progress messages. Default is \code{TRUE}.
#'
#' @return A list with six components:
#'   \describe{
#'     \item{shap_long}{A tidy data frame with columns \code{feature}, \code{time},
#'       \code{shap_value}, and \code{observation}.}
#'     \item{explainer}{A \code{survex} explainer object.}
#'     \item{eval_times}{The evaluation time points actually used.}
#'     \item{plots}{A list with \code{bar_plot} (feature importance) and
#'       \code{line_plot} (SHAP dynamics over time).}
#'     \item{original_features}{A data frame with the original feature values.}
#'   }
#'
#' @details
#' The function uses the \code{survex} package for efficient SHAP computation.
#' Key features:
#' \itemize{
#'   \item \strong{Time-dependent}: SHAP values are computed at multiple time points.
#'   \item \strong{Sampling acceleration}: Sub-samples time points and observations for speed.
#'   \item \strong{Native mlr3 support}: Handles factor/character columns without errors.
#' }
#'
#' @examples
#' \dontrun{
#' library(mlr3proba)
#' library(survival)
#' 
#' data("veteran", package = "survival")
#' task <- surv_create_surv_task(veteran, "time", "status")
#' learner <- lrn("surv.coxph")$train(task)
#' 
#' # Global explanation (population-level)
#' shap_result <- surv_explain_shap(
#'   learner = learner,
#'   task = task,
#'   type = "global",
#'   n_explain = 20,
#'   n_background = 20,
#'   n_timepoints = 5
#' )
#' 
#' # View bar plot
#' print(shap_result$plots$bar_plot)
#' 
#' # Local explanation (single patient)
#' shap_local <- surv_explain_shap(
#'   learner = learner,
#'   task = task,
#'   type = "local",
#'   n_explain = 1,
#'   n_background = 20
#' )
#' }
#'
#' @seealso \code{\link{surv_plot_shap_beeswarm}} for visualizing SHAP values
#' @export
surv_explain_shap <- function(
    learner,
    task,
    type               = c("local", "global"),
    n_explain          = NULL,
    n_background       = 50L,
    n_timepoints       = NULL,
    n_top_features     = 6L,
    bar_color          = "#2980b9",
    seed               = 123L,
    verbose            = TRUE) {
  .require_pkgs(c("survex", "shapviz"))
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  
  type <- match.arg(type)
  set.seed(seed)
  
  # ---- Input validation ----
  if (!inherits(learner, "LearnerSurv"))
    stop("learner must be mlr3::LearnerSurv. Got: ", class(learner)[1])
  if (!inherits(task, "TaskSurv"))
    stop("task must be mlr3::TaskSurv. Got: ", class(task)[1])
  
  if (n_background < 10L)
    warning("n_background < 10: estimates may be very noisy. Recommended >= 50.")
  
  # ---- Set defaults ----
  if (is.null(n_explain)) {
    n_explain <- if (type == "local") 20L else 50L
  }
  n_explain    <- min(as.integer(n_explain), nrow(task$data()))
  n_background <- min(as.integer(n_background), nrow(task$data()))
  
  if (verbose) {
    cat(sprintf("[SurvSHAP] mode=%s, n_explain=%d, n_background=%d\n",
                type, n_explain, n_background))
  }
  
  # ---- Build explainer ----
  data     <- as.data.frame(task$data())
  features <- data[, task$feature_names, drop = FALSE]
  
  target   <- survival::Surv(data[[task$target_names[1L]]],
                             data[[task$target_names[2L]]])
  
  predict_surv_fn <- function(model, newdata, times) {
    old_type <- model$predict_type
    model$predict_type <- "distr"
    on.exit(model$predict_type <- old_type, add = TRUE)
    
    time_col <- task$target_names[1L]
    status_col <- task$target_names[2L]
    
    tmp_df <- newdata
    tmp_df[[time_col]] <- 1
    tmp_df[[status_col]] <- 0
    
    tmp_task <- mlr3proba::TaskSurv$new("tmp", as.data.frame(tmp_df),
                                        time = time_col, event = status_col)
    pred <- model$predict(tmp_task)
    t(as.matrix(pred$distr$survival(times)))
  }
  
  explainer <- survex::explain_survival(
    learner, data = features, y = target,
    predict_survival_function = predict_surv_fn,
    label = learner$id, verbose = FALSE
  )
  
  # ---- Time-point subsampling for speed ----
  eval_times_full <- explainer$times
  if (!is.null(n_timepoints) && length(eval_times_full) > n_timepoints) {
    idx_subsample <- seq(1L, length(eval_times_full),
                         length.out = as.integer(n_timepoints))
    eval_times_use <- eval_times_full[idx_subsample]
    if (verbose) {
      cat(sprintf("[SurvSHAP] Subsampling times: %d -> %d points (%.1fx speedup)\n",
                  length(eval_times_full), length(eval_times_use),
                  length(eval_times_full) / length(eval_times_use)))
    }
    explainer$times <- eval_times_use
  }
  
  # ---- Sample observations to explain ----
  obs_idx <- sample(nrow(features), size = n_explain, replace = FALSE)
  new_obs <- features[obs_idx, , drop = FALSE]
  
  # ---- Compute SHAP (either local or global mode) ----
  if (type == "global") {
    if (verbose) cat("[SurvSHAP] Computing GLOBAL SurvSHAP(t)...\n")
    shap_obj <- tryCatch(
      survex::model_survshap(
        explainer,
        new_observation    = new_obs,
        N                  = n_background,
        calculation_method = "kernelshap",
        aggregation_method = "mean_absolute"
      ),
      error = function(e) {
        stop("model_survshap failed. Diagnostic:\n  ", conditionMessage(e))
      }
    )
  } else {
    if (verbose) cat("[SurvSHAP] Computing LOCAL SurvSHAP(t)...\n")
    shap_obj <- tryCatch(
      survex::predict_parts(
        explainer,
        new_observation = new_obs,
        type            = "survshap",
        output_type     = "survival",
        N               = n_background
      ),
      error = function(e) {
        stop("predict_parts failed. Diagnostic:\n  ", conditionMessage(e))
      }
    )
  }
  
  # ---- Convert to tidy long format ----
  shap_long <- .survshap_to_long(shap_obj, obs_idx, features)
  
  if (is.null(shap_long) || nrow(shap_long) == 0L)
    stop("No SHAP rows returned. Check task/learner compatibility.")
  
  # ---- Generate plots ----
  plots <- .generate_shap_plots(shap_long, n_top_features, bar_color,
                                learner$id, type)
  
  if (verbose) {
    cat(sprintf("[SurvSHAP] Complete. %d observations x %d features x %d times.\n",
                length(unique(shap_long$observation)),
                length(unique(shap_long$feature)),
                length(unique(shap_long$time[!is.na(shap_long$time)]))))
  }
  
  list(
    shap_long         = shap_long,
    explainer         = explainer,
    eval_times        = if (!is.null(n_timepoints)) eval_times_use else eval_times_full,
    plots             = plots,
    original_features = features
  )
}


# =========================================================================
# Beeswarm / Violin Plot 
# =========================================================================

#' Survival SHAP Beeswarm/Violin Summary Plot
#'
#' This function creates a beeswarm or violin summary plot for SHAP (SHapley 
#' Additive exPlanations) values from survival models. It aggregates SHAP values 
#' across observations and optionally at a specific time point, displaying the 
#' most important features based on mean absolute SHAP values.
#'
#' @param shap_result A list object returned by a survival SHAP calculation function,
#'   typically containing `shap_long` (long-format SHAP values) and optionally
#'   `original_features` (original feature values for coloring).
#' @param time_point A numeric value specifying the time point at which to aggregate
#'   SHAP values. If `NULL` or all SHAP values have missing time, SHAP values are
#'   averaged across all time points. Default is `NULL`.
#' @param top_n An integer specifying the number of top features to display based
#'   on mean absolute SHAP values. Default is `8L`.
#' @param method A character string specifying the plot type. Must be one of
#'   `"beeswarm"` (default) or `"violin"`.
#' @param color_low A character string specifying the color for low feature values
#'   in the color gradient. Default is `"#2c7bb6"` (blue).
#' @param color_high A character string specifying the color for high feature values
#'   in the color gradient. Default is `"#d7191c"` (red).
#' @param title A character string for the plot title. If `NULL`, a default title
#'   is generated with time point and sample size information. Default is `NULL`.
#'
#' @return A \code{ggplot} object representing the SHAP summary plot. Points are
#'   colored by feature values if `original_features` is available in `shap_result`.
#'
#' @details
#' The function first aggregates SHAP values from the long-format input. If a
#' `time_point` is specified, SHAP values are filtered to the closest available
#' evaluation time before aggregation; otherwise, values are averaged across all
#' time points. Features are ranked by mean absolute SHAP value, and the top
#' \code{top_n} features are displayed.
#'
#' Two visualization methods are supported:
#' \itemize{
#'   \item \code{"beeswarm"}: Points are distributed along the y-axis to avoid
#'     overlap, with optional coloring by feature values.
#'   \item \code{"violin"}: Violin plots show the distribution of SHAP values,
#'     with quasi-random points overlaid for individual observations.
#' }
#'
#' When `original_features` is provided in `shap_result`, points are colored by
#' the corresponding feature values. Numeric features use a continuous color
#' gradient, while categorical features use discrete colors. The function uses
#' the \pkg{ggbeeswarm} package for beeswarm and quasirandom geometries.
#'
#' @note
#' The `shap_result` object must contain a `shap_long` data frame with columns
#' `observation`, `feature`, `shap_value`, and optionally `time`. If
#' `original_features` is provided, it should be a data frame with observations
#' as row names and features as columns.
#'
#' This function requires the following packages: \pkg{ggplot2}, \pkg{ggbeeswarm},
#' \pkg{ggprism}, \pkg{dplyr}, and \pkg{tidyr}.
#'
#' @importFrom dplyr group_by summarise arrange desc slice rename left_join
#' @importFrom tidyr pivot_longer
#' @importFrom ggplot2 ggplot aes geom_vline theme element_text labs scale_color_gradient geom_violin
#' @importFrom ggbeeswarm geom_beeswarm geom_quasirandom
#' @importFrom ggprism theme_prism
#' @export
#'
#' @examples
#' \dontrun{
#' # Load required libraries
#' library(dplyr)
#' library(ggplot2)
#'
#' # Example SHAP result structure (simulated)
#' set.seed(123)
#' shap_long <- data.frame(
#'   observation = rep(1:50, each = 5),
#'   feature = rep(c("age", "sex", "bmi", "stage", "treatment"), 50),
#'   shap_value = rnorm(250, 0, 1),
#'   time = rep(c(12, 24, 36), length.out = 250)
#' )
#'
#' original_features <- data.frame(
#'   age = rnorm(50, 65, 10),
#'   sex = factor(sample(c("M", "F"), 50, replace = TRUE)),
#'   bmi = rnorm(50, 28, 5),
#'   stage = factor(sample(1:4, 50, replace = TRUE)),
#'   treatment = factor(sample(c("A", "B"), 50, replace = TRUE))
#' )
#' rownames(original_features) <- 1:50
#'
#' shap_result <- list(
#'   shap_long = shap_long,
#'   original_features = original_features
#' )
#'
#' # Basic beeswarm plot (averaged across time)
#' surv_plot_shap_beeswarm(shap_result, top_n = 5)
#'
#' # Plot at specific time point with custom colors
#' surv_plot_shap_beeswarm(
#'   shap_result,
#'   time_point = 24,
#'   top_n = 6,
#'   color_low = "darkblue",
#'   color_high = "darkred"
#' )
#'
#' # Violin plot method
#' surv_plot_shap_beeswarm(
#'   shap_result,
#'   method = "violin",
#'   top_n = 4,
#'   title = "SHAP Summary - Violin Plot"
#' )
#'
#' # Without feature coloring
#' shap_result_no_color <- list(shap_long = shap_long)
#' surv_plot_shap_beeswarm(shap_result_no_color, top_n = 5)
#' }
surv_plot_shap_beeswarm <- function(shap_result,
                                    time_point = NULL,
                                    top_n      = 8L,
                                    method     = c("beeswarm", "violin"),
                                    color_low  = "#2c7bb6",
                                    color_high = "#d7191c",
                                    title      = NULL) {
  
  method    <- match.arg(method)
  shap_long <- shap_result$shap_long
  
  if (is.null(shap_long) || nrow(shap_long) == 0L)
    stop("shap_long is empty.")
  
  n_obs <- length(unique(shap_long$observation))
  
  if (is.null(time_point) || all(is.na(shap_long$time))) {
    shap_agg   <- shap_long %>%
      dplyr::group_by(observation, feature) %>%
      dplyr::summarise(shap = mean(shap_value, na.rm = TRUE), .groups = "drop")
    time_label <- ""
  } else {
    eval_times <- sort(unique(shap_long$time[!is.na(shap_long$time)]))
    closest_t  <- eval_times[which.min(abs(eval_times - time_point))]
    shap_agg   <- shap_long %>%
      dplyr::filter(abs(time - closest_t) < 1e-9) %>%
      dplyr::rename(shap = shap_value)
    time_label <- sprintf(" (t = %.1f)", closest_t)
  }
  
  feat_imp <- shap_agg %>%
    dplyr::group_by(feature) %>%
    dplyr::summarise(mean_abs = mean(abs(shap), na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(mean_abs)) %>%
    dplyr::slice(seq_len(min(as.integer(top_n), dplyr::n())))
  
  top_features <- feat_imp$feature
  plot_df      <- shap_agg %>% dplyr::filter(feature %in% top_features)
  plot_df$feature <- factor(plot_df$feature, levels = rev(top_features))
  
  color_by_value <- FALSE
  is_numeric_scale <- FALSE
  
  if (!is.null(shap_result$original_features)) {
    var_vals <- shap_result$original_features
    
    var_vals[] <- lapply(var_vals, as.character)
    
    var_long <- tidyr::pivot_longer(
      cbind(observation = rownames(var_vals), var_vals),
      cols = -observation, names_to = "feature", values_to = "feature_value"
    )
    plot_df <- dplyr::left_join(plot_df, var_long, by = c("observation", "feature"))
    color_by_value <- !all(is.na(plot_df$feature_value))
    
    plot_df$feature_value_num <- suppressWarnings(as.numeric(as.character(plot_df$feature_value)))
    is_numeric_scale <- !all(is.na(plot_df$feature_value_num))
  }
  
  if (!requireNamespace("ggbeeswarm", quietly = TRUE))
    stop("Package 'ggbeeswarm' required.")
  
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = shap, y = feature))
  
  if (method == "beeswarm") {
    if (color_by_value) {
      if (is_numeric_scale) {
        p <- p + ggbeeswarm::geom_beeswarm(ggplot2::aes(color = feature_value_num), size = 2, cex = 2)
      } else {
        p <- p + ggbeeswarm::geom_beeswarm(ggplot2::aes(color = factor(feature_value)), size = 2, cex = 2)
      }
    } else {
      p <- p + ggbeeswarm::geom_beeswarm(ggplot2::aes(color = feature), size = 2, cex = 2)
    }
  } else {
    fill_aes <- if (color_by_value) {
      if (is_numeric_scale) ggplot2::aes(color = feature_value_num) else ggplot2::aes(color = factor(feature_value))
    } else {
      ggplot2::aes(color = feature)
    }
    p <- p + ggplot2::geom_violin(fill = "gray90", alpha = 0.5) + ggbeeswarm::geom_quasirandom(fill_aes, size = 2, width = 0.3)
  }
  
  p <- p +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    ggprism::theme_prism(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
  
  if (color_by_value) {
    if (is_numeric_scale) {
      p <- p + ggplot2::scale_color_gradient(low = color_low, high = color_high, name = "Feature Value")
    } else {
      p <- p + ggplot2::labs(color = "Category")
    }
  }
  
  if (is.null(title))
    title <- sprintf("SurvSHAP Summary%s (%d patients)", time_label, n_obs)
  p + ggplot2::labs(title = title, x = "SHAP value", y = NULL)
}


# ==============================================================================
# 9. Clinical Reporting & Subgroup Analysis
# ==============================================================================

#' Subgroup Forest Plot for Survival Models (with info.data Support)
#'
#' Creates a publication‑quality forest plot showing hazard ratios for a risk
#' score within subgroups defined by categorical variables. The function now
#' retrieves subgroup variables from both \code{survival.data} and \code{info.data}
#' of the \code{PrognosiX} object, so clinical metadata are fully accessible.
#'
#' @param learner A trained \code{mlr3} \code{LearnerSurv} object.
#' @param object A \code{TaskSurv} or \code{PrognosiX} object.
#' @param subgroup_vars Character vector of categorical column names.
#' @param prog Optional \code{PrognosiX} object; if provided, used for data extraction.
#' @param var_labels Optional named vector to relabel section headers.
#' @param level_order Optional named list of level order per variable.
#' @param ref_line Numeric. Reference vertical line (default 1).
#' @param xlim Numeric length‑2. If \code{NULL}, automatically computed.
#' @param ticks_at Numeric vector. If \code{NULL}, automatically computed.
#' @param ticks_digits Integer. Decimal digits for x-axis tick labels.
#' @param x_trans Passed to \code{forestploter::forest()}; \code{"log"} (default).
#' @param digits Integer for HR/CI decimals.
#' @param p_digits Integer for p‑value decimals.
#' @param box_col Color for the point‑estimate box.
#' @param ci_col Color for CI whiskers.
#' @param theme_args Named list passed to \code{forestploter::forest_theme()}.
#' @param arrow_labels Character length‑2 or NULL.
#' @param footnote Optional footnote string.
#' @param save_plot Logical; save plot to PDF.
#' @param save_dir Character; output directory.
#' @param file_name Character; output filename.
#' @param width Numeric; plot width (inches).
#' @param height Numeric; plot height (inches).
#'
#' @return Invisibly, a list with components \code{plot}, \code{data}, and \code{fits}.
#' @export
#' @examples
#' \dontrun{
#' veteran <- survival::veteran
#' task <- surv_create_surv_task(veteran, time_col = "time", event_col = "status")
#' lrn <- surv_get_learner("surv.coxph", task)
#' lrn$train(task)
#'
#' forest <- surv_plot_subgroup_forest(lrn, task, subgroup_vars = c("celltype", "trt"))
#' forest
#' }
surv_plot_subgroup_forest <- function(learner, object, subgroup_vars, prog = NULL,
                                      var_labels = NULL, level_order = NULL,
                                      ref_line = 1,
                                      xlim = NULL, ticks_at = NULL,
                                      ticks_digits = 2,
                                      x_trans = "log", digits = 2, p_digits = 3,
                                      box_col = "#377eb8", ci_col = "black",
                                      theme_args = list(), arrow_labels = NULL,
                                      footnote = NULL, save_plot = FALSE,
                                      save_dir = NULL, file_name = NULL,
                                      width = 8, height = 6) {
  
  # ---- package checks ----
  if (!requireNamespace("forestploter", quietly = TRUE)) {
    stop("Package 'forestploter' is required for this plot.\n",
         "Install it with: install.packages('forestploter')")
  }
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for Cox models.")
  }
  
  # ---- Phase 1: Resolve data sources ----
  if (inherits(object, "TaskSurv")) {
    task <- object
    row_filter <- task$row_ids
    cohort_name <- task$id
    if (is.null(prog)) {
      prog <- get0("prog", envir = parent.frame(), inherits = TRUE)
      if (is.null(prog)) prog <- get0("prog", envir = .GlobalEnv)
    }
    missing_in_task <- setdiff(subgroup_vars, task$backend$cols)
    if (length(missing_in_task) > 0L && is.null(prog)) {
      stop(sprintf(
        "Subgroup variables [%s] not found in Task backend. Provide 'prog'.",
        paste(missing_in_task, collapse = ", ")
      ))
    }
  } else if (inherits(object, "PrognosiX")) {
    prog <- object
    cohort_name <- "Full Cohort"
    task <- tryCatch(surv_extract_task(prog), error = function(e) NULL)
    if (!is.null(task)) {
      row_filter <- task$row_ids
    } else {
      row_filter <- 1:nrow(prog@survival.data)
    }
  } else {
    stop("'object' must be a TaskSurv or PrognosiX object.")
  }
  
  if (!is.null(task)) {
    time_col   <- task$target_names[1L]
    status_col <- task$target_names[2L]
  } else {
    time_col   <- prog@time_col %||% "time"
    status_col <- prog@status_col %||% "status"
  }
  
  # ---- Phase 2: Build a unified data frame (features + clinical vars) ----
  if (!is.null(prog) && inherits(prog, "PrognosiX")) {
    # Combine survival.data (features + time/status) with info.data (clinical)
    surv_df <- as.data.frame(prog@survival.data)
    info_df <- as.data.frame(prog@info.data)
    
    # Ensure row names align
    common_ids <- intersect(rownames(surv_df), rownames(info_df))
    if (length(common_ids) == 0) {
      stop("No common sample IDs between survival.data and info.data.")
    }
    surv_df <- surv_df[common_ids, , drop = FALSE]
    info_df <- info_df[common_ids, , drop = FALSE]
    
    # Start with surv_df, then add missing subgroup variables from info_df
    data <- surv_df
    for (v in subgroup_vars) {
      if (v %in% colnames(info_df) && !(v %in% colnames(data))) {
        data[[v]] <- info_df[[v]]
      }
    }
    # Check for still-missing variables
    missing_vars <- setdiff(subgroup_vars, colnames(data))
    if (length(missing_vars) > 0L) {
      warning("Variables not found in prog (neither survival.data nor info.data): ",
              paste(missing_vars, collapse = ", "))
    }
    
    # Keep only the variables we need (time, status, subgroup vars)
    needed_cols <- unique(c(time_col, status_col, subgroup_vars))
    data <- data[, intersect(needed_cols, colnames(data)), drop = FALSE]
    
  } else {
    # Fallback: use task data only (if prog not available)
    cols_to_fetch <- unique(c(time_col, status_col, subgroup_vars))
    valid_cols <- intersect(cols_to_fetch, task$backend$cols)
    data <- as.data.frame(task$backend$data(rows = row_filter, cols = valid_cols))
  }
  
  # Compute risk scores from the learner
  if (!is.null(task)) {
    predictions <- learner$predict(task)
    data$risk_score <- predictions$crank
  } else {
    stop("Unable to compute risk scores.")
  }
  
  # ---- Phase 3: Run Cox regressions per subgroup ----
  valid_vars <- intersect(subgroup_vars, colnames(data))
  if (length(valid_vars) == 0L) {
    stop("No valid subgroup variables found.")
  }
  
  results <- list()
  fit_list <- list()
  
  for (var in valid_vars) {
    if (all(is.na(data[[var]]))) next
    
    levels_var <- unique(na.omit(data[[var]]))
    if (!is.null(level_order) && !is.null(level_order[[var]])) {
      levels_var <- level_order[[var]][level_order[[var]] %in% levels_var]
    }
    
    for (lev in levels_var) {
      subset_data <- data[data[[var]] == lev & !is.na(data[[var]]), ]
      n_total  <- nrow(subset_data)
      n_events <- sum(subset_data[[status_col]], na.rm = TRUE)
      
      if (n_events < 5L) {
        message(sprintf("Skipping %s - %s (events=%d < 5).", var, lev, n_events))
        next
      }
      
      fit <- tryCatch({
        survival::coxph(
          survival::Surv(subset_data[[time_col]], subset_data[[status_col]]) ~ risk_score,
          data = subset_data
        )
      }, error = function(e) NULL)
      
      if (!is.null(fit)) {
        hr <- exp(stats::coef(fit))
        ci <- exp(confint(fit))
        if (is.na(hr) || is.infinite(hr) || any(is.na(ci))) next
        p_val <- summary(fit)$coefficients[1, "Pr(>|z|)"]
        
        results[[paste0(var, "_", lev)]] <- data.frame(
          Variable = var,
          Subgroup = as.character(lev),
          N        = n_total,
          HR       = as.numeric(hr),
          Lower    = as.numeric(ci[1L]),
          Upper    = as.numeric(ci[2L]),
          P        = p_val,
          stringsAsFactors = FALSE
        )
        fit_list[[paste0(var, "_", lev)]] <- fit
      }
    }
  }
  
  if (length(results) == 0L) {
    warning("No subgroups met the criteria. Returning NULL.")
    return(NULL)
  }
  
  res_df <- do.call(rbind, results)
  rownames(res_df) <- NULL
  
  # ---- Phase 4: Build forestploter display table ----
  rows <- list()
  
  for (var in unique(res_df$Variable)) {
    sub_df <- res_df[res_df$Variable == var, ]
    if (!is.null(level_order) && !is.null(level_order[[var]])) {
      sub_df <- sub_df[order(match(sub_df$Subgroup, level_order[[var]])), ]
    } else {
      sub_df <- sub_df[order(sub_df$Subgroup), ]
    }
    
    header_label <- if (!is.null(var_labels) && var %in% names(var_labels)) var_labels[var] else var
    rows[[length(rows) + 1]] <- data.frame(
      Label = header_label,
      N     = NA_integer_,
      HR    = NA_real_,
      Lower = NA_real_,
      Upper = NA_real_,
      P     = NA_real_,
      RowType = "header",
      stringsAsFactors = FALSE
    )
    
    for (i in seq_len(nrow(sub_df))) {
      rows[[length(rows) + 1]] <- data.frame(
        Label = paste0("    ", sub_df$Subgroup[i]),
        N     = sub_df$N[i],
        HR    = sub_df$HR[i],
        Lower = sub_df$Lower[i],
        Upper = sub_df$Upper[i],
        P     = sub_df$P[i],
        RowType = "subgroup",
        stringsAsFactors = FALSE
      )
    }
  }
  
  forest_df <- do.call(rbind, rows)
  if (is.null(forest_df) || nrow(forest_df) == 0) {
    stop("No rows to plot.")
  }
  
  # ---- Automated xlim and ticks ----
  if (is.null(xlim) || is.null(ticks_at)) {
    hr_vals <- forest_df$HR[!is.na(forest_df$HR) & is.finite(forest_df$HR)]
    lower_vals <- forest_df$Lower[!is.na(forest_df$Lower) & is.finite(forest_df$Lower)]
    upper_vals <- forest_df$Upper[!is.na(forest_df$Upper) & is.finite(forest_df$Upper)]
    all_vals <- c(hr_vals, lower_vals, upper_vals)
    all_vals <- all_vals[all_vals > 0]
    
    if (length(all_vals) > 0) {
      min_val <- min(all_vals, na.rm = TRUE)
      max_val <- max(all_vals, na.rm = TRUE)
      
      log_min <- log(min_val)
      log_max <- log(max_val)
      span <- log_max - log_min
      expand <- max(0.08, span * 0.6)
      new_min <- exp(log_min - expand)
      new_max <- exp(log_max + expand)
      
      new_min <- min(new_min, 1)
      new_max <- max(new_max, 1)
      
      if (new_max / new_min < 1.15) {
        mid <- sqrt(new_min * new_max)
        new_min <- mid / 1.15
        new_max <- mid * 1.15
      }
      
      if (is.null(xlim)) {
        xlim <- c(new_min, new_max)
      }
      
      if (is.null(ticks_at)) {
        log_range <- log(c(new_min, new_max))
        log_ticks <- pretty(log_range, n = 4)
        ticks <- exp(log_ticks)
        ticks <- ticks[ticks >= new_min * 0.99 & ticks <= new_max * 1.01]
        
        if (!any(abs(ticks - 1) < 0.0001)) {
          ticks <- sort(c(ticks, 1))
        }
        if (length(ticks) > 4) {
          ticks <- sort(ticks)
          keep_idx <- c(1, which.min(abs(ticks - 1)), length(ticks))
          if (length(ticks) >= 3) {
            mid_idx <- round(median(seq_along(ticks)))
            keep_idx <- sort(unique(c(keep_idx, mid_idx)))
          }
          ticks <- ticks[keep_idx]
        }
        ticks_at <- unique(round(ticks, 8))
        ticks_at <- ticks_at[ticks_at > 0]
      }
    } else {
      if (is.null(xlim)) xlim <- c(0.5, 2)
      if (is.null(ticks_at)) ticks_at <- c(0.5, 1, 2)
    }
  }
  
  # Safety checks
  if (is.null(xlim) || length(xlim) != 2 || any(!is.finite(xlim))) {
    xlim <- c(0.5, 2)
  }
  xlim <- sort(xlim)
  if (xlim[1] <= 0) xlim[1] <- 0.01
  
  if (!is.null(ticks_at)) {
    ticks_at <- ticks_at[ticks_at >= xlim[1] & ticks_at <= xlim[2]]
    ticks_at <- ticks_at[ticks_at > 0]
    if (length(ticks_at) > 5) {
      ticks_at <- sort(ticks_at)
      keep <- c(1, round(length(ticks_at)/2), length(ticks_at))
      one_idx <- which.min(abs(ticks_at - 1))
      keep <- sort(unique(c(keep, one_idx)))
      ticks_at <- ticks_at[keep]
    }
    if (length(ticks_at) < 2) {
      log_ticks <- pretty(log(c(xlim[1], xlim[2])), n = 3)
      ticks_at <- exp(log_ticks)
      ticks_at <- ticks_at[ticks_at >= xlim[1] & ticks_at <= xlim[2]]
    }
    ticks_at <- unique(sort(ticks_at))
  } else {
    log_ticks <- pretty(log(c(xlim[1], xlim[2])), n = 3)
    ticks_at <- exp(log_ticks)
    ticks_at <- ticks_at[ticks_at >= xlim[1] & ticks_at <= xlim[2]]
    ticks_at <- unique(sort(ticks_at))
  }
  
  # ---- Format columns ----
  fmt <- paste0("%.", digits, "f")
  forest_df$disp_hr <- ifelse(
    forest_df$RowType == "header", "",
    sprintf(paste0(fmt, " (", fmt, ", ", fmt, ")"),
            forest_df$HR, forest_df$Lower, forest_df$Upper)
  )
  forest_df$disp_p <- ifelse(
    forest_df$RowType == "header" | is.na(forest_df$P), "",
    formatC(forest_df$P, digits = p_digits, format = "f")
  )
  forest_df$disp_n <- ifelse(is.na(forest_df$N), "", forest_df$N)
  forest_df[[" "]] <- paste(rep(" ", 20), collapse = " ")
  
  display_df <- forest_df[, c("Label", "disp_n", " ", "disp_hr", "disp_p")]
  names(display_df) <- c(" ", "N", " ", "HR (95% CI)", "p value")
  
  is_summary <- forest_df$RowType == "header"
  
  # ---- Theme ----
  base_theme <- list(
    base_size    = 10,
    ci_pch       = 15,
    ci_col       = ci_col,
    ci_fill      = box_col,
    ci_lty       = 1,
    ci_lwd       = 1.5,
    ci_Theight   = 0.2,
    refline_lwd  = 1,
    refline_lty  = "dashed",
    refline_col  = "grey40",
    footnote_col = "grey50",
    xaxis_gp     = grid::gpar(fontsize = 9, fontfamily = "", cex = 0.9)
  )
  
  if (packageVersion("forestploter") >= "0.3.0") {
    base_theme$refline_gp <- grid::gpar(lwd = base_theme$refline_lwd,
                                        lty = base_theme$refline_lty,
                                        col = base_theme$refline_col)
    base_theme$footnote_gp <- grid::gpar(col = base_theme$footnote_col)
    base_theme$refline_lwd <- NULL
    base_theme$refline_lty <- NULL
    base_theme$refline_col <- NULL
    base_theme$footnote_col <- NULL
  }
  
  if (!is.null(arrow_labels)) {
    base_theme$arrow_lab  <- arrow_labels
    base_theme$arrow_type <- "open"
    base_theme$arrow_col  <- "black"
  }
  theme_args_final <- utils::modifyList(base_theme, theme_args)
  tm <- do.call(forestploter::forest_theme, theme_args_final)
  
  if (is.null(footnote)) {
    footnote <- ''
  }
  
  # ---- Draw ----
  p <- forestploter::forest(
    display_df,
    est          = forest_df$HR,
    lower        = forest_df$Lower,
    upper        = forest_df$Upper,
    ci_column    = 3,
    is_summary   = is_summary,
    ref_line     = ref_line,
    xlim         = xlim,
    ticks_at     = ticks_at,
    ticks_digits = ticks_digits,
    x_trans      = x_trans,
    footnote     = footnote,
    theme        = tm
  )
  print(p)
  
  # ---- Save ----
  if (save_plot) {
    if (is.null(save_dir)) save_dir <- getwd()
    if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)
    if (is.null(file_name)) file_name <- "subgroup_forest.pdf"
    grDevices::pdf(file.path(save_dir, file_name), width = width, height = height)
    plot(p)
    grDevices::dev.off()
  }
  
  invisible(list(plot = p, data = forest_df, fits = fit_list,
                 xlim = xlim, ticks_at = ticks_at, ticks_digits = ticks_digits))
}
# ==============================================================================
# 9. Stability & Sensitivity Analysis Module
# ==============================================================================

#' Robust Feature Stability Analysis for Sparse Survival Models
#'
#' Evaluates the stability of feature selection under repeated subsampling using
#' \code{glmnet::cv.glmnet} with Cox regression. Provides the Jaccard stability
#' index and selection frequencies for each feature.
#'
#' @param object A \code{PrognosiX} object, data frame, or \code{TaskSurv}.
#' @param time_col A character string specifying the name of the time column
#'   (required if \code{object} is a data frame). Default is \code{"time"}.
#' @param status_col A character string specifying the name of the status column
#'   (required if \code{object} is a data frame). Default is \code{"status"}.
#' @param n_repeat An integer specifying the number of subsampling iterations.
#'   Default is \code{30}.
#' @param train_ratio A numeric value specifying the proportion of data to sample
#'   each iteration. Default is \code{0.8}.
#' @param alpha Elastic net mixing parameter: 1 = LASSO, 0 = Ridge, 0.5 = elastic net.
#'   Default is \code{1}.
#' @param palette_name A character string specifying the name of the Wes Anderson
#'   palette. Default is \code{"AsteroidCity1"}.
#' @param seed An integer seed for reproducibility. Default is \code{2025}.
#' @param verbose A logical value. Print progress messages. Default is \code{TRUE}.
#'
#' @return A list with four components:
#'   \describe{
#'     \item{stability_index}{Jaccard stability index (mean pairwise Jaccard similarity).}
#'     \item{frequencies}{A data frame of features and their selection frequencies.}
#'     \item{plot}{A \code{ggplot} object of the top 15 features.}
#'     \item{success_rate}{The proportion of successful iterations.}
#'   }
#'
#' @examples
#' \dontrun{
#' veteran <- survival::veteran
#' task <- surv_create_surv_task(veteran, time_col = "time", event_col = "status")
#'
#' stab <- surv_analyze_feature_stability(task, "time", "status", n_repeat = 5, alpha = 1)
#' stab$stability_index
#'
#' abl <- surv_analyze_feature_ablation(task, "surv.coxph",
#'                                      features_to_test = c("karno", "celltype", "trt"))
#' abl$results
#'
#' sens <- surv_analyze_model_sensitivity(task, "surv.coxph", analysis_type = "sample_size")
#' sens$results
#' }
#'
#' @seealso \code{\link{surv_feature_selection_multi}} for multi-method selection
#' @export
surv_analyze_feature_stability <- function(object,
                                           time_col = "time",
                                           status_col = "status",
                                           n_repeat = 30,
                                           train_ratio = 0.8,
                                           alpha = 1,
                                           palette_name = "AsteroidCity1",
                                           seed = 2025,
                                           verbose = TRUE) {
  
  # Extract data
  if (inherits(object, "PrognosiX")) {
    data <- object@survival.data
    time_col <- object@time_col
    status_col <- object@status_col
  } else if (is.data.frame(object)) {
    data <- object
  } else if (inherits(object, "TaskSurv")) {
    data <- as.data.frame(object$data())
    time_col <- object$target_names[1]
    status_col <- object$target_names[2]
  } else {
    stop("object must be a PrognosiX object, data frame, or TaskSurv")
  }
  
  # Required packages
  if (!requireNamespace("glmnet", quietly = TRUE))
    stop("Package 'glmnet' is required for stability analysis.")
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required for plotting.")
  
  set.seed(seed)
  total_samples <- nrow(data)
  feature_cols <- setdiff(colnames(data), c(time_col, status_col))
  
  # One-hot encode factor features (robust, avoids mlr3 encoding issues)
  encode_data <- function(df) {
    df_encoded <- df[, c(time_col, status_col), drop = FALSE]
    for (col in feature_cols) {
      x <- df[[col]]
      if (is.factor(x) || is.character(x)) {
        x <- as.factor(x)
        dummies <- model.matrix(~ x - 1)
        colnames(dummies) <- paste0(col, "_", levels(x))
        df_encoded <- cbind(df_encoded, dummies)
      } else {
        df_encoded[[col]] <- x
      }
    }
    df_encoded <- df_encoded[, !duplicated(colnames(df_encoded))]
    colnames(df_encoded) <- make.names(colnames(df_encoded))
    return(df_encoded)
  }
  
  data_encoded <- encode_data(data)
  encoded_features <- setdiff(colnames(data_encoded), c(time_col, status_col))
  
  if (length(encoded_features) == 0) {
    stop("No features available after encoding. Check input data.")
  }
  
  if (verbose) {
    message(sprintf("\n[*] Starting Feature Stability Analysis (%d iterations)...", n_repeat))
    message(sprintf("    Subsample ratio: %.0f%% | Elastic net alpha = %.1f", train_ratio * 100, alpha))
    message(sprintf("    Original features: %d | Encoded features: %d", 
                    length(feature_cols), length(encoded_features)))
  }
  
  selected_sets <- list()
  success_count <- 0
  
  # Progress bar if interactive
  if (verbose && interactive() && requireNamespace("utils", quietly = TRUE)) {
    pb <- utils::txtProgressBar(min = 0, max = n_repeat, style = 3)
  } else {
    pb <- NULL
  }
  
  for (i in seq_len(n_repeat)) {
    idx <- sample(total_samples, size = floor(total_samples * train_ratio))
    sub_data <- data_encoded[idx, , drop = FALSE]
    
    y <- survival::Surv(sub_data[[time_col]], sub_data[[status_col]])
    x <- as.matrix(sub_data[, encoded_features, drop = FALSE])
    
    fit <- tryCatch({
      glmnet::cv.glmnet(x = x, y = y, family = "cox", alpha = alpha, nfolds = 5)
    }, error = function(e) {
      if (verbose && i <= 3) warning(sprintf("Iter %d failed: %s", i, e$message))
      NULL
    })
    
    if (is.null(fit)) {
      selected_sets[[i]] <- character(0)
      next
    }
    
    coefs <- as.matrix(stats::coef(fit, s = "lambda.min"))
    selected <- rownames(coefs)[coefs[, 1] != 0]
    selected <- setdiff(selected, "(Intercept)")
    
    if (length(selected) == 0) selected <- "none"
    selected_sets[[i]] <- selected
    success_count <- success_count + 1
    
    if (!is.null(pb)) utils::setTxtProgressBar(pb, i)
  }
  
  if (!is.null(pb)) close(pb)
  
  if (verbose) {
    message(sprintf("\n    Successful iterations: %d / %d", success_count, n_repeat))
  }
  
  if (success_count == 0) {
    warning("No successful iterations. Returning empty result.")
    return(list(stability_index = NA, frequencies = data.frame(), plot = NULL, success_rate = 0))
  }
  
  valid_sets <- selected_sets[sapply(selected_sets, length) > 0 & 
                                sapply(selected_sets, function(x) !all(x == "none"))]
  
  if (length(valid_sets) == 0) {
    warning("No features selected in any iteration. Try increasing sample size or changing alpha.")
    return(list(stability_index = NA, frequencies = data.frame(), plot = NULL, success_rate = 0))
  }
  
  # Selection frequencies
  all_selected <- unlist(valid_sets)
  freq_tab <- sort(table(all_selected), decreasing = TRUE)
  freq_df <- data.frame(
    Feature = names(freq_tab),
    Frequency = as.numeric(freq_tab) / length(valid_sets)
  )
  
  # Jaccard stability index
  stab_index <- NA
  if (length(valid_sets) > 1) {
    jaccard_vals <- c()
    for (i in seq_len(length(valid_sets) - 1)) {
      for (j in (i + 1):length(valid_sets)) {
        inter <- length(intersect(valid_sets[[i]], valid_sets[[j]]))
        union <- length(union(valid_sets[[i]], valid_sets[[j]]))
        if (union > 0) jaccard_vals <- c(jaccard_vals, inter / union)
      }
    }
    stab_index <- mean(jaccard_vals, na.rm = TRUE)
  }
  
  # Plot top 15 features with optional wesanderson color
  plot_df <- head(freq_df, 15)
  p <- NULL
  if (nrow(plot_df) > 0) {
    # Determine bar color
    if (requireNamespace("wesanderson", quietly = TRUE)) {
      bar_color <- wesanderson::wes_palette(palette_name, n = 1, type = "continuous")
    } else {
      bar_color <- "#2980b9"  # default blue
      if (verbose) message("    Note: Install 'wesanderson' for more colorful plots.")
    }
    
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = stats::reorder(Feature, Frequency), y = Frequency)) +
      ggplot2::geom_bar(stat = "identity", fill = bar_color, width = 0.6) +
      ggplot2::coord_flip() +
      ggplot2::scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
      ggplot2::labs(
        x = "Feature",
        y = "Selection Frequency",
        title = "Feature Selection Stability (LASSO/Elastic Net)",
        subtitle = sprintf(
          "Subsampling ratio: %.0f%% | Iterations: %d | Jaccard Index: %.3f",
          train_ratio * 100, length(valid_sets), stab_index
        )
      ) +
      ggprism::theme_prism(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
    print(p)
  }
  
  if (verbose) {
    message(sprintf("  [OK] Stability index (Jaccard): %.3f", stab_index))
  }
  
  list(
    stability_index = stab_index,
    frequencies = freq_df,
    plot = p,
    success_rate = success_count / n_repeat
  )
}

#' Analyze Model Performance Sensitivity
#'
#' Evaluates how model performance (C-index) changes under varying conditions
#' such as sample size or censoring rate. This helps assess the robustness of
#' the model to data perturbations.
#'
#' @param object A \code{TaskSurv} or \code{PrognosiX} object.
#' @param learner_id A character string specifying the learner ID (e.g., \code{"surv.coxph"}).
#' @param analysis_type A character string specifying the type of sensitivity
#'   analysis. Must be one of \code{"sample_size"} or \code{"censoring"}.
#' @param param_values A numeric vector of parameter values to test. For
#'   \code{"sample_size"}, these are proportions of the original sample
#'   (e.g., \code{c(0.3, 0.5, 0.7, 0.9, 1.0)}). For \code{"censoring"}, these
#'   are the nominal proportions of observed events to be re-censored and must
#'   lie in \eqn{[0, 1)} (e.g., \code{c(0.1, 0.2, 0.3, 0.5)}). If \code{NULL},
#'   reasonable defaults are used.
#' @param palette_name A character string (kept for compatibility, no longer used).
#'
#' @details
#' \strong{The censoring perturbation is non-informative.} Additional censoring
#' times are drawn as \eqn{C \sim \mathrm{Exp}(\lambda)} independently of the
#' event time \eqn{T}, and the observed time becomes \eqn{\min(C, T)}. The rate
#' \eqn{\lambda} is calibrated so that the expected fraction of re-censored
#' events equals the requested value:
#' \eqn{1 - \overline{\exp(-\lambda T)} = }\code{val}. Because only the
#' expectation is constrained, the realised fraction varies slightly between
#' replicates; it is reported in \code{Realized_Censor}, together with the
#' overall censoring rate of the perturbed data in \code{Total_Censor}. Keeping
#' the censoring time independent of the event time preserves the
#' independent-censoring assumption on which Cox, Kaplan-Meier and the C-index
#' rest, so a change in C-index can be read as robustness to random censoring.
#' Drawing censoring times from \code{runif(0, T_i)} would instead make the
#' censoring time depend on the individual event time (informative censoring),
#' with high-risk subjects censored earliest by construction; the resulting
#' curve could not be interpreted as robustness.
#'
#' \strong{Reading the curve.} Even under valid independent censoring the
#' C-index does not stay numerically constant as censoring increases: the set of
#' comparable pairs changes, so the estimate drifts. Read the trajectory as
#' ``no collapse in discrimination under censoring'' rather than as a monotone
#' trend. If a censoring-robust summary is wanted,
#' \code{mlr3::msr("surv.uno.cindex")} (IPCW-based) can be substituted for
#' \code{"surv.cindex"}.
#'
#' @return A list with two components:
#'   \describe{
#'     \item{results}{A data frame with columns \code{Parameter},
#'       \code{C_Index}, \code{SE}, \code{Realized_Censor} (realised fraction of
#'       events re-censored, directly comparable to \code{Parameter}) and
#'       \code{Total_Censor} (overall censoring rate of the perturbed data).
#'       Both censoring columns are \code{NA} for \code{"sample_size"}.}
#'     \item{plot}{A \code{ggplot} object showing the sensitivity trajectory.}
#'   }
#'
#' @examples
#' \dontrun{
#' library(mlr3proba)
#' library(survival)
#'
#' data("veteran", package = "survival")
#' task <- surv_create_surv_task(veteran, "time", "status")
#'
#' # Sample size sensitivity
#' sens <- surv_analyze_model_sensitivity(
#'   object = task,
#'   learner_id = "surv.coxph",
#'   analysis_type = "sample_size",
#'   param_values = c(0.3, 0.5, 0.7, 0.9)
#' )
#' print(sens$plot)
#' }
#'
#' @export
surv_analyze_model_sensitivity <- function(object, learner_id,
                                           analysis_type = c("sample_size", "censoring"),
                                           param_values = NULL,
                                           palette_name = "AsteroidCity1") {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  
  task          <- surv_extract_task(object)
  analysis_type <- match.arg(analysis_type)
  original_data <- data.table::as.data.table(task$data())
  
  base::message(sprintf("\n[*] Starting Sensitivity Analysis: %s...", analysis_type))
  
  # Default parameters if not provided
  if (base::is.null(param_values)) {
    if (analysis_type == "sample_size") param_values <- c(0.3, 0.5, 0.7, 0.9, 1.0)
    if (analysis_type == "censoring")   param_values <- c(0.1, 0.2, 0.3, 0.5)
  }
  if (analysis_type == "censoring" &&
      base::any(param_values < 0 | param_values >= 1)) {
    stop("For 'censoring', 'param_values' must lie in [0, 1).", call. = FALSE)
  }
  
  results <- base::data.frame(Parameter       = base::numeric(),
                              C_Index         = base::numeric(),
                              SE              = base::numeric(),
                              Realized_Censor = base::numeric(),
                              Total_Censor    = base::numeric())
  
  time_col   <- task$target_names[1L]
  status_col <- task$target_names[2L]
  
  for (val in param_values) {
    
    cv_scores <- base::rep(NA_real_, 5L)
    recens    <- base::rep(NA_real_, 5L)
    totcens   <- base::rep(NA_real_, 5L)
    
    for (fold in seq_len(5L)) {
      temp_data <- data.table::copy(original_data)
      
      if (analysis_type == "sample_size") {
        keep_idx  <- base::sample(base::nrow(temp_data),
                                  size = base::max(20L, base::floor(base::nrow(temp_data) * val)))
        temp_data <- temp_data[keep_idx, ]
        
      } else if (analysis_type == "censoring") {
        recens[fold] <- 0            # truthfully 0 when no re-censoring happens
        if (val > 0) {
          event_idx <- base::which(temp_data[[status_col]] == 1)
          if (base::length(event_idx)) {
            # Random (non-informative) censoring: C ~ Exp(lambda) drawn
            # independently of T, observed time = min(C, T).
            # lambda is calibrated so that the expected fraction of re-censored
            # events equals val: 1 - mean(exp(-lambda * T)) = val.
            # Do NOT use runif(0, T_i): that upper bound is the subject's own
            # event time, i.e. informative censoring, and it censors high-risk
            # subjects first by construction.
            tt  <- base::as.numeric(temp_data[[time_col]][event_idx])
            f   <- function(l) base::mean(base::exp(-l * tt)) - (1 - val)
            lam <- base::tryCatch(
              stats::uniroot(f, c(1e-8, 1e3) / base::mean(tt), tol = 1e-10)$root,
              error = function(e) NA_real_)
            
            if (base::is.finite(lam) && lam > 0) {
              ct  <- stats::rexp(base::length(tt), rate = lam)
              hit <- ct < tt
              temp_data[[time_col]][event_idx]        <- base::pmax(base::pmin(ct, tt), .Machine$double.eps)
              temp_data[[status_col]][event_idx[hit]] <- 0L
              recens[fold] <- base::mean(hit)
            }
          }
        }
        totcens[fold] <- base::mean(temp_data[[status_col]] == 0)
      }
      
      temp_task <- surv_create_surv_task(temp_data, task$target_names[1],
                                         task$target_names[2], id = "temp_sens")
      
      cv_scores[fold] <- base::tryCatch({
        rr <- mlr3::resample(temp_task, mlr3::lrn(learner_id),
                             mlr3::rsmp("cv", folds = 3), store_models = FALSE)
        rr$aggregate(mlr3::msr("surv.cindex"))
      }, error = function(e) NA_real_)
    }
    
    n_ok <- base::sum(!base::is.na(cv_scores))
    results <- base::rbind(results, base::data.frame(
      Parameter       = val,
      C_Index         = if (n_ok) base::mean(cv_scores, na.rm = TRUE) else NA_real_,
      SE              = if (n_ok > 1L) stats::sd(cv_scores, na.rm = TRUE) / base::sqrt(n_ok) else NA_real_,
      Realized_Censor = if (analysis_type == "censoring") base::mean(recens, na.rm = TRUE) else NA_real_,
      Total_Censor    = if (analysis_type == "censoring") base::mean(totcens, na.rm = TRUE) else NA_real_
    ))
  }
  
  x_label <- ifelse(analysis_type == "sample_size",
                    "Proportion of Total Sample Size",
                    "Nominal Additional Censoring Proportion\n(fraction of events re-censored)")
  
  p <- ggplot2::ggplot(results, ggplot2::aes(x = Parameter, y = C_Index)) +
    ggplot2::geom_line(color = "black", linewidth = 1) +
    ggplot2::geom_point(color = "black", size = 3) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = C_Index - SE, ymax = C_Index + SE),
                           width = 0.01, color = "grey50") +
    ggplot2::labs(
      x = x_label,
      y = "Cross-Validated C-Index (+/- SE)",
      title = "Model Sensitivity Analysis",
      subtitle = sprintf("Model: %s | Perturbation: %s", learner_id, analysis_type)
    ) +
    ggprism::theme_prism(base_size = 14) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
  
  base::print(p)
  base::message("  [OK] Sensitivity analysis complete.")
  base::list(results = results, plot = p)
}

#' Feature Ablation Sensitivity Analysis
#'
#' Evaluates the impact of removing individual features on model performance.
#' For each feature, the model is retrained without that feature and the change
#' in C-index is recorded.
#'
#' @param object A \code{TaskSurv} or \code{PrognosiX} object.
#' @param learner_id A character string specifying the learner ID (e.g., \code{"surv.coxph"}).
#' @param features_to_test A character vector of feature names to test. If \code{NULL},
#'   tests all features in the task. Default is \code{NULL}.
#'
#' @return A list with three components:
#'   \describe{
#'     \item{results}{A data frame with columns: \code{Feature_Removed}, \code{New_CIndex},
#'       and \code{Performance_Drop}.}
#'     \item{plot}{A \code{ggplot} object showing the performance drop for each feature.}
#'     \item{baseline}{The baseline C-index with all features.}
#'   }
#' @details
#' The function:
#' \enumerate{
#'   \item Calculates baseline performance using all features.
#'   \item For each feature, creates a task without that feature and evaluates performance.
#'   \item Reports the drop in C-index for each feature.
#'   \item Creates a bar plot sorted by impact magnitude.
#' }
#'
#' @examples
#' \dontrun{
#' library(mlr3proba)
#' library(survival)
#' 
#' data("veteran", package = "survival")
#' task <- surv_create_surv_task(veteran, "time", "status")
#' 
#' # Ablation analysis on all features
#' ablation <- surv_analyze_feature_ablation(
#'   object = task,
#'   learner_id = "surv.coxph"
#' )
#' print(ablation$plot)
#' 
#' # Test specific features
#' ablation_subset <- surv_analyze_feature_ablation(
#'   object = task,
#'   learner_id = "surv.coxph",
#'   features_to_test = c("age", "karno", "celltype")
#' )
#' }
#'
#' @export
surv_analyze_feature_ablation <- function(object, learner_id, features_to_test = NULL) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  rsmp <- mlr3::rsmp
  msr <- mlr3::msr
  resample <- mlr3::resample
  task <- surv_extract_task(object)
  
  if (is.null(features_to_test)) {
    features_to_test <- task$feature_names
  }
  
  message(sprintf("\n[*] Starting Feature Ablation Analysis for %d features...", length(features_to_test)))
  
  # 1. Calculate Baseline Performance (using all features)
  learner <- surv_get_learner(learner_id, task)
  
  # Use a small 3-fold CV to get a stable baseline
  resampling <- mlr3::rsmp("cv", folds = 3)
  baseline_rr <- mlr3::resample(task, learner, resampling, store_models = FALSE)
  baseline_cindex <- baseline_rr$aggregate(mlr3::msr("surv.cindex"))
  
  results <- list()
  
  # 2. Iterate and Remove Each Feature
  for (feat in features_to_test) {
    # Create a task without the specific feature
    remaining_feats <- setdiff(task$feature_names, feat)
    temp_task <- task$clone()$select(remaining_feats)
    
    # Evaluate model performance without this feature
    temp_rr <- tryCatch({
      mlr3::resample(temp_task, learner, resampling, store_models = FALSE)
    }, error = function(e) NULL)
    
    if (!is.null(temp_rr)) {
      new_cindex <- temp_rr$aggregate(mlr3::msr("surv.cindex"))
      drop <- baseline_cindex - new_cindex
      
      results[[feat]] <- data.frame(
        Feature_Removed = feat,
        New_CIndex = new_cindex,
        Performance_Drop = drop
      )
    }
  }
  
  res_df <- do.call(rbind, results)
  res_df <- res_df[order(-res_df$Performance_Drop), ] # Sort by impact
  
  # 3. Generate Visualization
  p <- ggplot2::ggplot(res_df, ggplot2::aes(x = stats::reorder(Feature_Removed, Performance_Drop), y = Performance_Drop)) +
    ggplot2::geom_bar(stat = "identity", fill = ifelse(res_df$Performance_Drop > 0, "#E67E22", "#95A5A6")) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      x = "Feature Removed",
      y = "Drop in C-Index (Baseline - New)",
      title = "Feature Ablation Sensitivity Analysis",
      subtitle = sprintf("Baseline C-Index (Full Model): %.4f", baseline_cindex)
    ) +
    ggprism::theme_prism()
  
  print(p)
  message("  [OK] Feature ablation analysis complete.")
  
  return(list(results = res_df, plot = p, baseline = baseline_cindex))
}

# ==============================================================================
# 11. Clinical Validation: Calibration & Time-dependent AUC

#' Calibration Metrics for Survival Predictions
#' @description
#' Quantifies the calibration of a fitted \pkg{mlr3proba} survival learner at a
#' single, pre-specified time point \eqn{t}. Both aggregate error measures
#' (CITL, calibration intercept/slope, O/E ratio) and the smoothed calibration
#' curve family proposed by Austin et al. (2020) (ICI, E50, E90, Emax) are
#' returned, together with decile-style grouped Kaplan-Meier data that can be
#' fed directly into a calibration plot. A cross-check ICI computed with
#' \code{mlr3proba}'s own measure is returned alongside, because the two
#' estimators smooth the calibration curve differently and do not give
#' identical numbers.
#'
#' Predictions are obtained by calling \code{learner$predict(task)} on the full
#' task; the learner itself is neither retrained nor modified.
#'
#' @param learner A trained \code{\link[mlr3proba]{LearnerSurv}}. Its
#'   \code{$model} slot must be non-\code{NULL}, and \code{predict()} must
#'   return a survival distribution (\code{$distr}) that supports
#'   \code{$survival(time_point)}.
#' @param object An object from which the underlying survival task is
#'   recovered via \code{.surv_get_task()}, i.e. the task the learner was
#'   fitted on. All metrics are computed on that task's observations.
#' @param time_point Numeric scalar, the evaluation horizon \eqn{t}. Must be
#'   positive and must not exceed the largest observed follow-up time.
#'   Defaults to \code{median(time)} when \code{NULL}.
#' @param n_bins Integer \eqn{\ge 2}. Number of quantile groups of the
#'   predicted survival probabilities used for the grouped Kaplan-Meier
#'   calibration data (default \code{10}). Has no effect on CITL, slope, O/E
#'   or the ICI family.
#' @param min_per_bin Integer \eqn{\ge 2}. Minimum number of subjects required
#'   per group when building the grouped calibration data; groups that fall
#'   below this size are handled by \code{.calib_groups()} (default \code{10}).
#' @param eps Numeric in \eqn{(0, 0.5)}. Clipping bound applied to predicted
#'   risks before the complementary log-log transformation, so that
#'   \eqn{\log(-\log(1-p))} stays finite (default \code{1e-6}). The same value
#'   is passed to the cross-check \code{msr("surv.calib_index")}, so that the
#'   two ICI estimates differ only in their smoother.
#' @param ici_df Integer \eqn{\ge 1}. Degrees of freedom of the natural cubic
#'   spline in the complementary log-log calibration model underlying ICI,
#'   E50, E90 and Emax (default \code{3}).
#' @param ci_method Character. Confidence-interval strategy: \code{"bootstrap"}
#'   (percentile bootstrap over subjects, default), \code{"wald"}
#'   (model-based Wald intervals; delta method for the O/E ratio, and no
#'   interval for the ICI family), or \code{"none"}.
#' @param n_boot Integer \eqn{\ge 0}. Number of bootstrap resamples; only used
#'   when \code{ci_method = "bootstrap"} (default \code{500}).
#' @param conf_level Numeric in \eqn{(0, 1)}. Two-sided confidence level
#'   (default \code{0.95}).
#' @param seed Optional integer. If supplied, \code{set.seed(seed)} is called
#'   before resampling so that bootstrap intervals are reproducible.
#'
#' @details
#' \strong{Metric definitions} (all computed at \code{time_point}):
#' \describe{
#'   \item{CITL}{Calibration-in-the-large: IPCW-weighted logistic regression of
#'     the observed event indicator on the predicted risk with the slope fixed
#'     at 1; the intercept is the CITL. Ideal value 0.}
#'   \item{Calibration intercept / slope}{IPCW-weighted logistic regression of
#'     the event indicator on the complementary log-log transformed predicted
#'     risk. Ideal values 0 and 1.}
#'   \item{O/E ratio}{Observed event risk from the Kaplan-Meier estimate,
#'     \eqn{1 - \hat{S}_{KM}(t)}, divided by the mean predicted risk. Ideal
#'     value 1; interval computed on the log scale.}
#'   \item{ICI, E50, E90, Emax}{Integrated calibration index, median, 90th
#'     percentile and maximum of the absolute difference between the smoothed
#'     calibration curve and the diagonal, as in Austin et al. (2020).
#'     Ideal value 0.}
#' }
#'
#' \strong{Apparent estimates.} The metrics are computed on the data the
#' learner was fitted on, so they are apparent (in-sample) values and are
#' optimistic. They need to be contrasted with an internal validation such as
#' bootstrap or cross-validation based optimism correction before being
#' reported as measures of model performance.
#'
#' \strong{IPCW stability.} When censoring is heavy at \code{time_point}, the
#' inverse probability of censoring weights become large and the weighted
#' estimators (CITL, intercept, slope) lose precision. A warning is issued
#' when the largest weight exceeds 20; consider an earlier \code{time_point}.
#'
#' \strong{Bootstrap.} Resamples in which no event is observed are discarded.
#' A percentile interval is returned only when at least
#' \code{max(20, 0.5 * n_boot)} finite replicates are available, otherwise the
#' corresponding bounds are \code{NA}. \code{n_boot_success} reports how many
#' replicates were complete.
#'
#' \strong{Smoother and comparability of the ICI family.} The ICI family here
#' is obtained by fitting a Cox model to a natural spline of the complementary
#' log-log transformed predicted risk and reading the smoothed risk off the
#' baseline hazard at \eqn{t}: \eqn{1 - \exp(-H_0(t)\exp(lp))}.
#' \code{mlr3proba::msr("surv.calib_index")} estimates the same target with
#' \code{polspline::hare()} on the same scale instead. Both are legitimate
#' estimators of the integrated calibration index, but their finite-sample
#' values differ materially: on \code{survival::veteran} with
#' \code{surv.coxph} at \eqn{t = 90} the ICI is about 0.013 here and about 0.030
#' from \code{mlr3proba}, and even the ordering of ICI across time points can
#' change. The difference comes from the smoother, not from a defect, so the
#' two numbers must never be reported side by side as if they were the same
#' quantity. \code{reference_ICI_mlr3proba} makes the discrepancy visible on
#' identical predictions; report one of the two definitions in a paper, state
#' which smoother was used, and prefer the \code{mlr3proba} version when the
#' result has to be comparable with other studies.
#'
#' @return An object of class \code{c("surv_calibration_metrics", "list")} with
#'   elements:
#' \describe{
#'   \item{\code{metrics}}{Data frame with columns \code{metric},
#'     \code{estimate}, \code{lower}, \code{upper} and \code{ideal_value}, one
#'     row per metric.}
#'   \item{\code{CITL}, \code{calibration_intercept}, \code{calibration_slope},
#'     \code{OE_ratio}, \code{ICI}, \code{E50}, \code{E90}, \code{Emax}}{Numeric
#'     scalars, duplicated from \code{metrics} for convenience.}
#'   \item{\code{observed_event_risk}, \code{expected_event_risk}}{Numeric
#'     scalars defining the O/E ratio.}
#'   \item{\code{calibration_data}}{Grouped Kaplan-Meier data with predicted and
#'     observed survival per bin, suitable for plotting.}
#'   \item{\code{time_point}, \code{n}, \code{n_ipcw}}{Evaluation horizon, number
#'     of subjects and number of subjects contributing a non-zero IPCW weight.}
#'   \item{\code{ci_method}, \code{n_boot_success}}{Interval method actually used
#'     and the number of complete bootstrap replicates (\code{NA} when no
#'     bootstrap was run).}
#'   \item{\code{method}}{Named list of plain-text descriptions of the
#'     estimators, intended for tables and captions. The ICI entry states the
#'     smoother that was used and that the values are not interchangeable with
#'     \code{msr("surv.calib_index")}.}
#'   \item{\code{reference_ICI_mlr3proba}}{ICI recomputed with
#'     \code{mlr3proba::msr("surv.calib_index")} on exactly the same
#'     predictions, for cross-checking only (\code{NA} if the measure cannot be
#'     scored). It is not part of \code{metrics} and no interval is attached.}
#' }
#'
#' @seealso \code{\link[mlr3proba]{LearnerSurv}}
#'
#' @examples
#' \dontrun{
#' library(mlr3proba)
#'
#' task <- tsk("rats")
#' learner <- lrn("surv.coxph")$train(task)
#'
#' cal <- surv_calibration_metrics(
#'   learner    = learner,
#'   object     = task,
#'   time_point = 60,
#'   ci_method  = "bootstrap",
#'   n_boot     = 200,
#'   seed       = 42
#' )
#'
#' cal$metrics
#' head(cal$calibration_data)
#'
#' # Cross-check against mlr3proba's own smoother; the two are not identical
#' c(self_built = cal$ICI, mlr3proba = cal$reference_ICI_mlr3proba)
#' }
#'
#' @export
surv_calibration_metrics <- function(
    learner,
    object,
    time_point = NULL,
    n_bins = 10L,
    min_per_bin = 10L,
    eps = 1e-6,
    ici_df = 3L,
    ci_method = c("bootstrap", "wald", "none"),
    n_boot = 500L,
    conf_level = 0.95,
    seed = NULL
) {
  ci_method <- match.arg(ci_method)
  
  # ---- 1. validation -------------------------------------------------
  if (missing(learner) || is.null(learner) ||
      !inherits(learner, "LearnerSurv")) {
    stop("'learner' must be a trained mlr3 survival learner.", call. = FALSE)
  }
  if (is.null(learner$model)) {
    stop("'learner' does not appear to be trained.", call. = FALSE)
  }
  task <- .surv_get_task(object)
  
  check_integer <- function(x, name, minimum) {
    if (length(x) != 1L || !is.numeric(x) || is.na(x) ||
        !is.finite(x) || x != as.integer(x) || x < minimum) {
      stop(sprintf("'%s' must be an integer >= %d.", name, minimum),
           call. = FALSE)
    }
    as.integer(x)
  }
  n_bins      <- check_integer(n_bins, "n_bins", 2L)
  min_per_bin <- check_integer(min_per_bin, "min_per_bin", 2L)
  ici_df      <- check_integer(ici_df, "ici_df", 1L)
  n_boot      <- check_integer(n_boot, "n_boot", 0L)
  
  if (length(eps) != 1L || !is.numeric(eps) || !is.finite(eps) ||
      eps <= 0 || eps >= 0.5) {
    stop("'eps' must be a finite number between 0 and 0.5.", call. = FALSE)
  }
  if (length(conf_level) != 1L || conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be in (0, 1).", call. = FALSE)
  }
  
  # ---- 2. outcome data -----------------------------------------------
  tn <- task$target_names
  if (length(tn) < 2L) {
    stop("The survival task must have time and event variables.",
         call. = FALSE)
  }
  od <- task$data(cols = tn)
  time   <- as.numeric(od[[1L]])
  status <- as.numeric(od[[2L]])
  n <- length(time)
  
  if (n < 10L) stop("At least 10 observations are required.", call. = FALSE)
  if (any(!is.finite(time)) || any(time < 0)) {
    stop("Survival times must be finite and non-negative.", call. = FALSE)
  }
  if (anyNA(status) || any(!status %in% c(0, 1))) {
    stop("The event indicator must contain only 0 and 1.", call. = FALSE)
  }
  if (sum(status == 1) < 1L) {
    stop("At least one observed event is required.", call. = FALSE)
  }
  
  if (is.null(time_point)) time_point <- stats::median(time)
  if (length(time_point) != 1L || !is.numeric(time_point) ||
      !is.finite(time_point) || time_point <= 0) {
    stop("'time_point' must be a finite positive scalar.", call. = FALSE)
  }
  if (time_point > max(time)) {
    stop("'time_point' exceeds the maximum observed follow-up time.",
         call. = FALSE)
  }
  
  # ---- 3. predictions (learner is NOT modified) -----------------------
  prediction <- tryCatch(
    learner$predict(task),
    error = function(e) {
      stop(sprintf("Survival prediction failed: %s", conditionMessage(e)),
           call. = FALSE)
    }
  )
  if (is.null(prediction$distr)) {
    stop("The learner does not return a survival distribution ('distr').",
         call. = FALSE)
  }
  pred_surv <- tryCatch(
    as.numeric(prediction$distr$survival(time_point)),
    error = function(e) {
      stop(sprintf("Unable to extract survival probabilities: %s",
                   conditionMessage(e)), call. = FALSE)
    }
  )
  if (length(pred_surv) != n) {
    stop("Predicted survival length does not match the task.", call. = FALSE)
  }
  if (any(!is.finite(pred_surv)) || any(pred_surv < 0 | pred_surv > 1)) {
    stop("Predicted survival must be finite and within [0, 1].",
         call. = FALSE)
  }
  
  # ---- 4. point estimates --------------------------------------------
  core <- .calib_core(time, status, pred_surv, time_point, eps, ici_df)
  est  <- core$est
  
  if (is.finite(core$max_weight) && core$max_weight > 20) {
    warning(sprintf(
      "Largest IPCW weight is %.1f: the censoring survival at the evaluation time is very small, so IPCW-based estimates (CITL/intercept/slope) are unstable. Consider an earlier time_point.",
      core$max_weight), call. = FALSE)
  }
  
  # ---- 5. confidence intervals ---------------------------------------
  keys <- names(est)
  lower <- upper <- stats::setNames(rep(NA_real_, length(keys)), keys)
  n_boot_ok <- NA_integer_
  alpha <- 1 - conf_level
  z <- stats::qnorm(1 - alpha / 2)
  
  if (ci_method == "wald") {
    for (k in c("CITL", "intercept", "slope")) {
      if (is.finite(est[k]) && is.finite(core$se[k])) {
        lower[k] <- est[k] - z * core$se[k]
        upper[k] <- est[k] + z * core$se[k]
      }
    }
    if (is.finite(est["OE"]) && est["OE"] > 0 && is.finite(core$se["logOE"])) {
      lower["OE"] <- est["OE"] * exp(-z * core$se["logOE"])
      upper["OE"] <- est["OE"] * exp( z * core$se["logOE"])
    }
  } else if (ci_method == "bootstrap" && n_boot > 0L) {
    if (!is.null(seed)) set.seed(seed)
    boot_mat <- matrix(NA_real_, n_boot, length(keys),
                       dimnames = list(NULL, keys))
    for (b in seq_len(n_boot)) {
      idx <- sample.int(n, n, replace = TRUE)
      if (sum(status[idx] == 1) < 1L) next
      boot_mat[b, ] <- tryCatch(
        suppressWarnings(
          .calib_core(time[idx], status[idx], pred_surv[idx],
                      time_point, eps, ici_df)$est
        ),
        error = function(e) rep(NA_real_, length(keys))
      )
    }
    for (k in keys) {
      v <- boot_mat[, k]
      v <- v[is.finite(v)]
      if (length(v) >= max(20L, 0.5 * n_boot)) {
        qq <- stats::quantile(v, c(alpha / 2, 1 - alpha / 2), names = FALSE)
        lower[k] <- qq[1L]
        upper[k] <- qq[2L]
      }
    }
    n_boot_ok <- sum(stats::complete.cases(boot_mat))
  }
  
  # ---- 6. grouped KM data --------------------------------------------
  grouped_data <- .calib_groups(time, status, pred_surv, time_point,
                                n_bins, min_per_bin)
  
  # ---- 7. output -----------------------------------------------------
  metrics <- data.frame(
    metric = c("CITL", "Calibration intercept", "Calibration slope",
               "O/E ratio", "ICI", "E50", "E90", "Emax"),
    estimate = unname(est[c("CITL", "intercept", "slope", "OE",
                            "ICI", "E50", "E90", "Emax")]),
    lower = unname(lower[c("CITL", "intercept", "slope", "OE",
                           "ICI", "E50", "E90", "Emax")]),
    upper = unname(upper[c("CITL", "intercept", "slope", "OE",
                           "ICI", "E50", "E90", "Emax")]),
    ideal_value = c(0, 0, 1, 1, 0, 0, 0, 0),
    stringsAsFactors = FALSE
  )
  
  # Reference value on identical predictions but with mlr3proba's smoother
  # (polspline::hare). Kept alongside so the two definitions are visibly
  # different instead of silently conflicting.
  ref_ici <- tryCatch(
    prediction$score(mlr3::msr("surv.calib_index",
                               method = "ICI",
                               time   = time_point,
                               eps    = eps)),
    error = function(e) NA_real_
  )
  
  result <- list(
    metrics = metrics,
    CITL = unname(est["CITL"]),
    calibration_intercept = unname(est["intercept"]),
    calibration_slope = unname(est["slope"]),
    OE_ratio = unname(est["OE"]),
    ICI = unname(est["ICI"]),
    E50 = unname(est["E50"]),
    E90 = unname(est["E90"]),
    Emax = unname(est["Emax"]),
    observed_event_risk = core$obs_risk,
    expected_event_risk = core$exp_risk,
    calibration_data = grouped_data,
    time_point = time_point,
    n = n,
    n_ipcw = core$n_ipcw,
    ci_method = ci_method,
    n_boot_success = n_boot_ok,
    method = list(
      ICI_E50_E90_Emax = paste(
        "Austin et al. (2020): Cox model on a natural spline of cloglog(predicted risk);",
        "smoothed risk = 1 - exp(-H0(t) * exp(lp)); apparent estimates.",
        "Smoother differs from msr('surv.calib_index') (polspline::hare + phare);",
        "the two are NOT interchangeable."
      ),
      CITL_intercept_slope = "IPCW-weighted logistic regression",
      OE_ratio = "(1 - Kaplan-Meier) / mean predicted risk",
      CI = switch(ci_method,
                  bootstrap = "Percentile bootstrap over subjects (predictions fixed)",
                  wald = "Model-based Wald (approximate); delta method for O/E; none for ICI-family",
                  none = "not computed"),
      grouped_calibration = "Kaplan-Meier by predicted-survival quantiles"
    ),
    reference_ICI_mlr3proba = ref_ici
  )
  class(result) <- c("surv_calibration_metrics", "list")
  result
}



# ======================================================================
# Internal helpers
# ======================================================================

.surv_get_task <- function(object) {
  task <- if (inherits(object, "PrognosiX")) object$task else object
  if (is.null(task) || !inherits(task, "TaskSurv")) {
    stop("'object' must be a TaskSurv or a PrognosiX object containing one.",
         call. = FALSE)
  }
  task
}

# IPCW weights at t0. Cases: 1/G(T-); controls: 1/G(t0); censored <= t0: excluded.
.calib_ipcw <- function(time, status, t0) {
  known <- (status == 1 & time <= t0) | (time > t0)
  y <- as.integer(status == 1 & time <= t0)
  
  cf <- survival::survfit(survival::Surv(time, 1 - status) ~ 1)
  ct <- cf$time
  cs <- cf$surv
  
  G_left <- function(x) {
    idx <- findInterval(x, ct, left.open = TRUE)
    ifelse(idx <= 0L, 1, cs[pmax(idx, 1L)])
  }
  G_right <- function(x) {
    idx <- findInterval(x, ct)
    ifelse(idx <= 0L, 1, cs[pmax(idx, 1L)])
  }
  
  w <- rep(0, length(time))
  case <- known & y == 1L
  ctrl <- known & y == 0L
  w[case] <- 1 / G_left(time[case])
  w[ctrl] <- 1 / G_right(t0)
  w[!is.finite(w) | w < 0] <- NA_real_
  list(known = known, y = y, w = w)
}

# Austin et al. (2020) ICI / E50 / E90 / Emax.
.calib_austin <- function(time, status, pred_event, t0, df, eps) {
  p <- pmin(pmax(pred_event, eps), 1 - eps)
  cll <- log(-log(1 - p))
  if (stats::sd(cll) < 1e-8) stop("Predictions have no variability.")
  
  dat <- data.frame(time = time, status = status, cll = cll)
  fit <- survival::coxph(
    survival::Surv(time, status) ~ splines::ns(cll, df = df),
    data = dat
  )
  lp <- as.numeric(stats::predict(fit, type = "lp"))
  bh <- survival::basehaz(fit, centered = TRUE)
  h0 <- bh$hazard[bh$time <= t0]
  h0 <- if (length(h0)) utils::tail(h0, 1L) else 0
  
  smoothed <- 1 - exp(-h0 * exp(lp))
  d <- abs(smoothed - p)
  c(ICI = mean(d),
    E50 = stats::median(d),
    E90 = unname(stats::quantile(d, 0.9)),
    Emax = max(d))
}

# All eight metrics for one (resampled) dataset.
.calib_core <- function(time, status, pred_surv, t0, eps, ici_df) {
  keys <- c("CITL", "intercept", "slope", "OE", "ICI", "E50", "E90", "Emax")
  est <- stats::setNames(rep(NA_real_, length(keys)), keys)
  se  <- c(CITL = NA_real_, intercept = NA_real_, slope = NA_real_,
           logOE = NA_real_)
  pred_event <- 1 - pred_surv
  
  # ICI family
  est[c("ICI", "E50", "E90", "Emax")] <- tryCatch(
    .calib_austin(time, status, pred_event, t0, ici_df, eps),
    error = function(e) rep(NA_real_, 4L)
  )
  
  # IPCW logistic models
  ip <- .calib_ipcw(time, status, t0)
  ok <- ip$known & is.finite(ip$w) & ip$w > 0
  y  <- ip$y[ok]
  w  <- ip$w[ok]
  lp <- stats::qlogis(pmin(pmax(pred_event[ok], eps), 1 - eps))
  n_ipcw <- length(y)
  
  if (n_ipcw >= 10L && length(unique(y)) == 2L) {
    f1 <- tryCatch(
      suppressWarnings(stats::glm(y ~ 1 + offset(lp),
                                  family = stats::binomial(), weights = w)),
      error = function(e) NULL)
    if (!is.null(f1)) {
      cf <- stats::coef(summary(f1))
      est["CITL"] <- cf["(Intercept)", "Estimate"]
      se["CITL"]  <- cf["(Intercept)", "Std. Error"]
    }
    f2 <- tryCatch(
      suppressWarnings(stats::glm(y ~ lp,
                                  family = stats::binomial(), weights = w)),
      error = function(e) NULL)
    if (!is.null(f2)) {
      cf <- stats::coef(summary(f2))
      est["intercept"] <- cf["(Intercept)", "Estimate"]
      se["intercept"]  <- cf["(Intercept)", "Std. Error"]
      if ("lp" %in% rownames(cf)) {
        est["slope"] <- cf["lp", "Estimate"]
        se["slope"]  <- cf["lp", "Std. Error"]
      }
    }
  }
  
  # O/E with Kaplan-Meier observed risk
  sm <- summary(survival::survfit(survival::Surv(time, status) ~ 1),
                times = t0, extend = TRUE)
  obs_risk <- 1 - sm$surv[1L]
  exp_risk <- mean(pred_event)
  if (is.finite(obs_risk) && exp_risk > 0) {
    est["OE"] <- obs_risk / exp_risk
    if (obs_risk > 0 && length(sm$std.err)) {
      se["logOE"] <- sm$std.err[1L] / obs_risk
    }
  }
  
  list(est = est, se = se, n_ipcw = n_ipcw,
       max_weight = if (length(w)) max(w) else NA_real_,
       obs_risk = obs_risk, exp_risk = exp_risk)
}

# Grouped Kaplan-Meier calibration data.
.calib_groups <- function(time, status, pred_surv, t0, n_bins, min_per_bin) {
  n <- length(time)
  target_groups <- min(n_bins, max(2L, floor(n / min_per_bin)))
  brks <- unique(as.numeric(stats::quantile(
    pred_surv, probs = seq(0, 1, length.out = target_groups + 1L),
    na.rm = TRUE, names = FALSE)))
  if (length(brks) < 3L) return(data.frame())
  
  gid <- cut(pred_surv, breaks = brks, include.lowest = TRUE, labels = FALSE)
  gd <- data.frame(time = time, status = status,
                   predicted_survival = pred_surv, group = gid)
  gd <- gd[!is.na(gd$group), , drop = FALSE]
  
  res <- lapply(sort(unique(gd$group)), function(g) {
    d <- gd[gd$group == g, , drop = FALSE]
    observed <- lower <- upper <- NA_real_
    
    # Only estimate if the group is actually followed up to t0
    if (nrow(d) > 0L && max(d$time) >= t0) {
      sm <- tryCatch({
        km <- survival::survfit(survival::Surv(time, status) ~ 1,
                                data = d, conf.type = "log-log")
        summary(km, times = t0)
      }, error = function(e) NULL)
      if (!is.null(sm) && length(sm$surv) > 0L) {
        observed <- as.numeric(sm$surv[1L])
        lower <- as.numeric(sm$lower[1L])
        upper <- as.numeric(sm$upper[1L])
      }
    }
    data.frame(group = g, n = nrow(d),
               predicted_survival = mean(d$predicted_survival),
               observed_survival = observed,
               lower = lower, upper = upper)
  })
  res <- Filter(Negate(is.null), res)
  if (length(res)) do.call(rbind, res) else data.frame()
}

# Common axis limits for x and y. With adaptive = TRUE the lower/upper
# bounds are shrunk to the data range, but identically for both axes, so
# together with coord_fixed() the diagonal stays at 45 degrees.
.calib_axis_limits <- function(df, show_ci, adaptive, pad = 0.04) {
  if (!isTRUE(adaptive)) return(c(0, 1))
  v <- c(df$predicted_survival, df$observed_survival)
  if (isTRUE(show_ci)) v <- c(v, df$lower, df$upper)
  v <- v[is.finite(v)]
  if (!length(v)) return(c(0, 1))
  lo <- min(v)
  hi <- max(v)
  span <- max(hi - lo, 0.05)
  c(max(0, lo - pad * span), min(1, hi + pad * span))
}

.calib_axis_layers <- function(lims, adaptive) {
  brks <- pretty(lims, n = 5)
  brks <- brks[brks >= lims[1L] - 1e-9 & brks <= lims[2L] + 1e-9]
  list(
    ggplot2::scale_x_continuous(breaks = brks),
    ggplot2::scale_y_continuous(breaks = brks),
    ggplot2::coord_fixed(ratio = 1, xlim = lims, ylim = lims,
                         expand = !isTRUE(adaptive))
  )
}


# ======================================================================
# Plot: single dataset
# ======================================================================

#' Plot Survival Calibration Curve
#'
#' @param learner A trained mlr3 survival learner.
#' @param object A TaskSurv or PrognosiX object.
#' @param time_point Evaluation time. If NULL, median follow-up is used.
#' @param n_bins Number of calibration groups.
#' @param min_per_bin Target minimum number of observations per group.
#' @param ici_df Degrees of freedom of the spline used for ICI.
#' @param show_ci Whether to display Kaplan-Meier confidence intervals.
#' @param print_metrics Whether to display metrics in the subtitle.
#' @param title Optional plot title.
#' @param adaptive_axis If TRUE, both axes start/end at the same data-driven
#'   limits (keeping a 45-degree diagonal) instead of fixed 0-1.
#'
#' @return A ggplot object.
#' @export
surv_plot_calibration <- function(
    learner,
    object,
    time_point = NULL,
    n_bins = 10L,
    min_per_bin = 10L,
    ici_df = 3L,
    show_ci = TRUE,
    print_metrics = TRUE,
    title = NULL,
    adaptive_axis = FALSE
) {
  metrics <- surv_calibration_metrics(
    learner = learner, object = object, time_point = time_point,
    n_bins = n_bins, min_per_bin = min_per_bin,
    ici_df = ici_df, ci_method = "none"
  )
  
  cal_df <- metrics$calibration_data
  if (is.null(cal_df) || nrow(cal_df) < 2L ||
      sum(is.finite(cal_df$observed_survival)) < 2L) {
    stop("Insufficient estimable calibration groups to draw the curve.",
         call. = FALSE)
  }
  
  if (is.null(title)) {
    title <- sprintf("Survival Calibration at Time %.2f", metrics$time_point)
  }
  subtitle <- NULL
  if (isTRUE(print_metrics)) {
    subtitle <- sprintf(
      "CITL = %.3f | Intercept = %.3f | Slope = %.3f | ICI = %.3f",
      metrics$CITL, metrics$calibration_intercept,
      metrics$calibration_slope, metrics$ICI)
  }
  
  lims <- .calib_axis_limits(cal_df, show_ci, adaptive_axis)
  
  p <- ggplot2::ggplot(
    cal_df,
    ggplot2::aes(x = predicted_survival, y = observed_survival)
  ) +
    ggplot2::geom_abline(intercept = 0, slope = 1,
                         linetype = "dashed", color = "grey50")
  
  if (isTRUE(show_ci)) {
    p <- p + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lower, ymax = upper),
      width = 0.015 * diff(lims), na.rm = TRUE, alpha = 0.7)
  }
  
  p <- p +
    ggplot2::geom_line(linewidth = 0.7, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(size = n), alpha = 0.85,
                        na.rm = TRUE) +
    .calib_axis_layers(lims, adaptive_axis) +
    ggplot2::labs(
      title = title, subtitle = subtitle,
      x = "Predicted survival probability",
      y = "Observed survival probability (Kaplan-Meier)",
      size = "Group size") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      panel.grid.minor = ggplot2::element_blank())
  
  attr(p, "calibration_metrics") <- metrics
  p
}


# ======================================================================
# Plot: training vs validation
# ======================================================================

#' Compare Survival Calibration Between Training and Validation Sets
#'
#' @inheritParams surv_plot_calibration
#' @param train_task Training TaskSurv or PrognosiX object.
#' @param val_task Validation TaskSurv or PrognosiX object.
#' @param adaptive_axis If TRUE, both axes use the same data-driven limits
#'   (computed over training and validation together), keeping the diagonal
#'   at 45 degrees.
#'
#' @return A ggplot object.
#' @export
surv_plot_comparison_calibration <- function(
    learner,
    train_task,
    val_task,
    time_point = NULL,
    n_bins = 10L,
    min_per_bin = 10L,
    ici_df = 3L,
    show_ci = TRUE,
    print_metrics = TRUE,
    adaptive_axis = FALSE
) {
  if (is.null(time_point)) {
    tr <- .surv_get_task(train_task)
    tn <- tr$target_names
    d <- as.data.frame(tr$data(cols = tn))
    tt <- d[[tn[1L]]]
    ts <- d[[tn[2L]]]
    ok <- is.finite(tt) & tt >= 0 & is.finite(ts) & ts %in% c(0, 1)
    if (!any(ok)) stop("No valid training survival observations.",
                       call. = FALSE)
    time_point <- stats::median(tt[ok])
  }
  
  train_metrics <- surv_calibration_metrics(
    learner, train_task, time_point = time_point, n_bins = n_bins,
    min_per_bin = min_per_bin, ici_df = ici_df, ci_method = "none")
  val_metrics <- surv_calibration_metrics(
    learner, val_task, time_point = time_point, n_bins = n_bins,
    min_per_bin = min_per_bin, ici_df = ici_df, ci_method = "none")
  
  train_df <- train_metrics$calibration_data
  val_df <- val_metrics$calibration_data
  if (is.null(train_df) || nrow(train_df) < 2L) {
    stop("Insufficient estimable training calibration groups.", call. = FALSE)
  }
  if (is.null(val_df) || nrow(val_df) < 2L) {
    stop("Insufficient estimable validation calibration groups.",
         call. = FALSE)
  }
  
  train_df$dataset <- "Training"
  val_df$dataset <- "Validation"
  plot_df <- rbind(train_df, val_df)
  
  subtitle <- NULL
  if (isTRUE(print_metrics)) {
    subtitle <- sprintf(
      paste0("Training ICI = %.3f | Validation ICI = %.3f\n",
             "Training slope = %.3f | Validation slope = %.3f"),
      train_metrics$ICI, val_metrics$ICI,
      train_metrics$calibration_slope, val_metrics$calibration_slope)
  }
  
  lims <- .calib_axis_limits(plot_df, show_ci, adaptive_axis)
  
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = predicted_survival, y = observed_survival,
                 color = dataset, group = dataset)
  ) +
    ggplot2::geom_abline(intercept = 0, slope = 1,
                         linetype = "dashed", color = "grey50")
  
  if (isTRUE(show_ci)) {
    p <- p + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lower, ymax = upper),
      width = 0.015 * diff(lims), alpha = 0.6, na.rm = TRUE)
  }
  
  p <- p +
    ggplot2::geom_line(linewidth = 0.8, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(size = n), alpha = 0.85,
                        na.rm = TRUE) +
    .calib_axis_layers(lims, adaptive_axis) +
    ggplot2::labs(
      title = sprintf("Training vs Validation Calibration at Time %.2f",
                      time_point),
      subtitle = subtitle,
      x = "Predicted survival probability",
      y = "Observed survival probability (Kaplan-Meier)",
      color = "Dataset", size = "Group size") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      panel.grid.minor = ggplot2::element_blank())
  
  attr(p, "training_metrics") <- train_metrics
  attr(p, "validation_metrics") <- val_metrics
  p
}

#' Plot Multi-Timepoint Cumulative AUC Comparison (wesanderson + ggprism)
#'
#' Computes cumulative/time-dependent ROC AUC across two learners on a
#' survival task and renders a publication-ready figure using
#' \code{wesanderson} palettes and \code{ggprism::theme_prism()}. When
#' \code{time_points} is \code{NULL}, evaluation times are derived automatically
#' from \code{time_quantiles} of follow-up time.
#'
#' @param learner1 Primary trained \code{mlr3} survival learner (\code{"crank"}).
#' @param learner2 Reference/comparator trained \code{mlr3} survival learner (e.g. Cox).
#' @param object A \code{TaskSurv} or \code{PrognosiX} object.
#' @param time_points Optional numeric vector of evaluation time points. When
#'   \code{NULL}, computed automatically from \code{time_quantiles}.
#' @param time_quantiles Numeric vector of probabilities in \code{(0, 1)} used to
#'   generate default \code{time_points} when \code{time_points} is \code{NULL}.
#'   Default is \code{c(0.25, 0.50, 0.75)}.
#' @param labels Character vector of length 2 for \code{learner1} and \code{learner2}.
#' @param wes_palette_name Character string specifying a \code{wesanderson} palette
#'   name (e.g., \code{"Royal1"}, \code{"AsteroidCity1"}, \code{"Darjeeling1"}).
#'   Default is \code{"Royal1"}.
#' @param palette Optional character vector of length 2 overriding
#'   \code{wes_palette_name}. If \code{NULL}, colors are extracted from
#'   \code{wesanderson::wes_palette()}.
#' @param ylim Optional numeric vector \code{c(lower, upper)} for the y-axis.
#'   If supplied, it overrides \code{ylim_adaptive}.
#' @param ylim_adaptive Logical; if \code{TRUE} (default), the y-axis range is
#'   computed from the AUC values (always containing \code{ref_line}), rounded to
#'   multiples of 0.05 and clipped to \code{[0, 1]}. If \code{FALSE}, a fixed
#'   range \code{c(0, 1)} is used.
#' @param ref_line Numeric; position of the dashed reference line. Default is \code{0.5}.
#' @param base_size Numeric base font size passed to \code{theme_prism()}.
#'   Default is \code{12}.
#' @param save_plot Logical; whether to save as PDF. Default is \code{TRUE}.
#' @param save_dir Output directory; defaults to \code{sub_dir("03_evaluation")} if available.
#' @param filename Output PDF filename. Default is \code{"auc_cum_timepoints.pdf"}.
#' @param width Plot width in inches. Default is \code{8}.
#' @param height Plot height in inches. Default is \code{5.5}.
#'
#' @return A \code{ggplot} object.
#' @importFrom rlang .data
#' @export
surv_plot_auc_cum_timepoints <- function(
    learner1,
    learner2,
    object,
    time_points = NULL,
    time_quantiles = c(0.25, 0.50, 0.75),
    labels = c("Best Model", "Cox Reference"),
    wes_palette_name = "Royal1",
    palette = NULL,
    ylim = NULL,
    ylim_adaptive = TRUE,
    ref_line = 0.5,
    base_size = 12,
    save_plot = TRUE,
    save_dir = NULL,
    filename = "auc_cum_timepoints.pdf",
    width = 8,
    height = 5.5
) {
  if (!requireNamespace("timeROC", quietly = TRUE)) {
    stop("Package 'timeROC' is required for time-dependent AUC calculation.", call. = FALSE)
  }
  
  # y-limits from the data (always contain the reference line), clipped to [0, 1]
  .auc_ylim <- function(x, ref = 0.5, pad_frac = 0.35, min_span = 0.2, step = 0.05) {
    x <- x[is.finite(x)]
    if (!length(x)) return(c(0, 1))
    rng  <- range(c(x, ref))
    span <- max(diff(rng), min_span)
    mid  <- mean(rng)
    half <- span / 2 * (1 + pad_frac)
    c(max(0, floor((mid - half) / step) * step),
      min(1, ceiling((mid + half) / step) * step))
  }
  
  task_obj <- if (inherits(object, "TaskSurv")) {
    object
  } else if (!is.null(object$task)) {
    object$task
  } else {
    stop("'object' must be a TaskSurv or contain a '$task' element.", call. = FALSE)
  }
  
  df <- as.data.frame(task_obj$data())
  
  if (is.null(time_points)) {
    if (!is.numeric(time_quantiles) || length(time_quantiles) < 1L ||
        any(!is.finite(time_quantiles)) || any(time_quantiles <= 0) || any(time_quantiles >= 1)) {
      stop("'time_quantiles' must be a numeric vector strictly between 0 and 1.", call. = FALSE)
    }
    valid_t <- df$time[is.finite(df$time) & df$time > 0]
    if (length(valid_t) == 0L) {
      stop("No positive finite follow-up times available to compute default time points.", call. = FALSE)
    }
    # Clamp below max follow-up so timeROC has follow-up beyond the last evaluation point
    max_safe_t <- max(valid_t) * 0.99
    time_points <- unique(as.numeric(stats::quantile(valid_t, probs = time_quantiles, na.rm = TRUE)))
    time_points <- pmin(time_points, max_safe_t)
    time_points <- sort(unique(round(time_points, 3)))
    message("Auto-selected time_points from quantiles (",
            paste(time_quantiles, collapse = ", "), "): ",
            paste(time_points, collapse = ", "))
  }
  
  r1 <- learner1$predict(task_obj)$crank
  r2 <- learner2$predict(task_obj)$crank
  
  calc_auc_df <- function(marker, model_label) {
    res <- timeROC::timeROC(
      T = df$time,
      delta = df$status,
      marker = marker,
      cause = 1,
      times = time_points,
      iid = FALSE
    )
    data.frame(
      time = time_points,
      auc = as.numeric(res$AUC),
      model = model_label,
      stringsAsFactors = FALSE
    )
  }
  
  plot_df <- rbind(
    calc_auc_df(r1, labels[1]),
    calc_auc_df(r2, labels[2])
  )
  plot_df <- plot_df[is.finite(plot_df$auc), , drop = FALSE]
  if (nrow(plot_df) == 0L) {
    stop("No finite AUC values were computed; cannot draw the plot.", call. = FALSE)
  }
  plot_df$model <- factor(plot_df$model, levels = labels)
  
  # ---- y-axis limits ----
  if (!is.null(ylim)) {
    # 1) user-specified range has top priority
    if (!is.numeric(ylim) || length(ylim) != 2L || any(!is.finite(ylim)) || ylim[1] >= ylim[2]) {
      stop("'ylim' must be a numeric vector c(lower, upper) with lower < upper.", call. = FALSE)
    }
    yl <- ylim
  } else if (isTRUE(ylim_adaptive)) {
    # 2) adaptive range based on data (always contains ref_line)
    yl <- .auc_ylim(plot_df$auc, ref = ref_line)
  } else {
    # 3) no adaptation
    yl <- c(0, 1)
  }
  
  if (is.null(palette)) {
    if (!requireNamespace("wesanderson", quietly = TRUE)) {
      stop("Package 'wesanderson' is required when 'palette' is NULL.", call. = FALSE)
    }
    pal_raw <- as.character(wesanderson::wes_palette(wes_palette_name, type = "discrete"))
    if (length(pal_raw) < 2L) {
      stop("Selected wesanderson palette must contain at least 2 colors.", call. = FALSE)
    }
    idx <- if (identical(wes_palette_name, "Royal1") && length(pal_raw) >= 4L) {
      c(2L, 4L)
    } else {
      c(1L, 2L)
    }
    palette <- pal_raw[idx]
  }
  
  prism_theme <- if (requireNamespace("ggprism", quietly = TRUE)) {
    ggprism::theme_prism(base_size = base_size)
  } else {
    ggplot2::theme_classic(base_size = base_size)
  }
  
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data$time, y = .data$auc, color = .data$model, group = .data$model)
  ) +
    ggplot2::geom_hline(yintercept = ref_line, linetype = "dashed", color = "#7F8C8D", linewidth = 0.6) +
    ggplot2::geom_line(linewidth = 1.05) +
    ggplot2::geom_point(size = 2.8) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.2f", .data$auc)),
      vjust = -0.9,
      size = 3.2,
      show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = palette) +
    ggplot2::scale_x_continuous(breaks = time_points) +
    ggplot2::scale_y_continuous(breaks = function(l) pretty(l, n = 5)) +
    ggplot2::coord_cartesian(ylim = yl) +
    ggplot2::labs(
      title = "Time-Dependent AUC Across Evaluation Time Points",
      x = "Follow-up Time",
      y = "Time-Dependent AUC",
      color = NULL
    ) +
    prism_theme +
    ggplot2::theme(
      legend.position = "top",
      panel.grid.major.y = ggplot2::element_line(color = "#EAECEE", linewidth = 0.4)
    )
  
  if (isTRUE(save_plot)) {
    if (is.null(save_dir)) {
      save_dir <- if (exists("sub_dir", mode = "function")) sub_dir("03_evaluation") else getwd()
    }
    if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(
      filename = file.path(save_dir, filename),
      plot = p,
      width = width,
      height = height
    )
  }
  
  p
}

#' Continuous Cumulative/Dynamic AUC Curve (timeROC)
#' The  functions evaluates a dense grid of times and (optionally) draws pointwise bootstrap
#' percentile confidence bands.
#'
#' Cases: T <= t with event; controls: T > t. Higher \code{crank} must mean
#' higher risk for every learner (direction is not checked).
#'
#' @param learners A trained mlr3 survival learner, or a (named) list of them.
#' @param object A \code{TaskSurv} or \code{PrognosiX} object
#'   (converted with \code{surv_extract_task()}).
#' @param time_points Optional numeric vector of evaluation times. If NULL a
#'   grid of \code{n_grid} quantiles of the observed event times between
#'   \code{grid_probs} is used.
#' @param n_grid Number of grid points when \code{time_points} is NULL.
#' @param grid_probs Lower/upper event-time quantiles bounding the grid.
#'   Times that do not satisfy \code{min_events}/\code{min_controls} are
#'   dropped (with a message).
#' @param n_boot Bootstrap replicates for pointwise CIs (0 = no CI).
#' @param conf_level Confidence level.
#' @param seed Seed for the bootstrap (caller's RNG state is restored).
#' @param min_events,min_controls Minimum cases/controls at each time.
#' @param min_boot_valid Minimum number of valid bootstrap AUCs needed for a
#'   CI at a time point (default 80\% of \code{n_boot}).
#' @param y_limits Optional length-2 y-axis limits. NULL = data range
#'   (always containing 0.5), no silent clipping.
#' @param save_plot,save_dir,file_name,width,height Optional PDF output.
#'
#' @return A list of class \code{surv_auc_curve} with \code{plot},
#'   \code{data} (Model, Time, AUC, Lower, Upper, N_boot_valid) and
#'   \code{diagnostics}.
#' @export
surv_plot_auc_cum_curve <- function(
    learners,
    object,
    time_points = NULL,
    n_grid = 25L,
    grid_probs = c(0.05, 0.90),
    n_boot = 500L,
    conf_level = 0.95,
    seed = 123L,
    min_events = 10L,
    min_controls = 10L,
    min_boot_valid = NULL,
    y_limits = NULL,
    save_plot = FALSE,
    save_dir = NULL,
    file_name = "auc_curve_timeROC.pdf",
    width = 7,
    height = 5
) {
  for (pkg in c("timeROC", "ggplot2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required.", pkg), call. = FALSE)
    }
  }
  
  # ---- argument checks ------------------------------------------------
  is_int <- function(x, lo) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x == as.integer(x) && x >= lo
  }
  if (!is_int(n_grid, 3L)) stop("'n_grid' must be an integer >= 3.", call. = FALSE)
  if (!is_int(n_boot, 0L)) stop("'n_boot' must be an integer >= 0.", call. = FALSE)
  if (n_boot > 0L && n_boot < 100L) {
    stop("'n_boot' must be 0 or >= 100.", call. = FALSE)
  }
  if (!is_int(min_events, 1L) || !is_int(min_controls, 1L)) {
    stop("'min_events' and 'min_controls' must be positive integers.",
         call. = FALSE)
  }
  if (!is.numeric(grid_probs) || length(grid_probs) != 2L ||
      any(!is.finite(grid_probs)) || grid_probs[1L] <= 0 ||
      grid_probs[2L] >= 1 || grid_probs[1L] >= grid_probs[2L]) {
    stop("'grid_probs' must be two increasing values in (0, 1).",
         call. = FALSE)
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be in (0, 1).", call. = FALSE)
  }
  n_boot <- as.integer(n_boot)
  if (is.null(min_boot_valid)) {
    min_boot_valid <- max(20L, ceiling(0.8 * n_boot))
  }
  if (!is.null(y_limits) &&
      (!is.numeric(y_limits) || length(y_limits) != 2L ||
       y_limits[1L] >= y_limits[2L])) {
    stop("'y_limits' must be NULL or two increasing numbers.", call. = FALSE)
  }
  
  # ---- learners -------------------------------------------------------
  if (is.function(learners$predict)) learners <- list(learners)
  if (!is.list(learners) || length(learners) < 1L) {
    stop("'learners' must be a learner or a non-empty list of learners.",
         call. = FALSE)
  }
  nm <- names(learners)
  if (is.null(nm)) nm <- rep("", length(learners))
  for (i in seq_along(learners)) {
    if (!nzchar(nm[i])) {
      id <- tryCatch(learners[[i]]$id, error = function(e) NULL)
      nm[i] <- if (is.character(id) && length(id) == 1L && nzchar(id)) {
        id
      } else {
        paste0("Model ", i)
      }
    }
    if (!is.function(learners[[i]]$predict)) {
      stop("Learner '", nm[i], "' has no predict() method.", call. = FALSE)
    }
  }
  model_names <- make.unique(nm)
  names(learners) <- model_names
  n_models <- length(learners)
  
  # timeROC evaluates Surv() without a namespace prefix, so it fails
  # (silently -> NA AUC) when 'survival' is not attached.
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  if (!"package:survival" %in% search()) {
    suppressPackageStartupMessages(attachNamespace("survival"))
    on.exit(try(detach("package:survival", character.only = TRUE),
                silent = TRUE), add = TRUE)
  }
  
  message("IMPORTANT: higher 'crank' must indicate higher event risk for ",
          "EVERY learner; direction is not checked or harmonised.")
  
  # ---- outcome data ---------------------------------------------------
  task <- surv_extract_task(object)
  dat <- as.data.frame(task$data())
  tn <- task$target_names
  if (length(tn) != 2L || !all(tn %in% names(dat))) {
    stop("The survival task must have time and event targets.", call. = FALSE)
  }
  # Convert via character ONLY for factor/character input: a numeric
  # round-trip through as.character() perturbs times by ~1e-12 and can flip
  # an observation exactly at an evaluation time from case to control.
  to_num <- function(v) {
    if (is.factor(v) || is.character(v)) {
      suppressWarnings(as.numeric(as.character(v)))
    } else {
      as.numeric(v)
    }
  }
  time <- to_num(dat[[tn[1L]]])
  status <- to_num(dat[[tn[2L]]])
  n <- length(time)
  if (n < 10L || anyNA(time) || any(!is.finite(time)) || any(time <= 0)) {
    stop("Invalid survival times (need >= 10 finite positive values).",
         call. = FALSE)
  }
  if (anyNA(status) || !all(status %in% c(0, 1))) {
    stop("The event indicator must be 0/1 without missing values.",
         call. = FALSE)
  }
  if (sum(status == 1) < min_events) {
    stop("Fewer observed events than 'min_events'.", call. = FALSE)
  }
  if (sum(status == 0) < 1L) {
    stop("At least one censored observation is required for IPCW.",
         call. = FALSE)
  }
  
  # ---- time grid ------------------------------------------------------
  if (is.null(time_points)) {
    ev <- time[status == 1]
    time_points <- as.numeric(stats::quantile(
      ev, probs = seq(grid_probs[1L], grid_probs[2L], length.out = n_grid),
      names = FALSE, type = 2))
  } else if (!is.numeric(time_points) || any(!is.finite(time_points)) ||
             any(time_points <= 0)) {
    stop("'time_points' must be finite positive numbers.", call. = FALSE)
  }
  time_points <- sort(unique(as.numeric(time_points)))
  
  n_cases <- vapply(time_points,
                    function(tp) sum(status == 1 & time <= tp), numeric(1L))
  n_ctrl <- vapply(time_points, function(tp) sum(time > tp), numeric(1L))
  keep <- n_cases >= min_events & n_ctrl >= min_controls &
    time_points < max(time)
  if (any(!keep)) {
    message(sprintf("Dropped %d time point(s) with too few cases/controls.",
                    sum(!keep)))
  }
  feas <- data.frame(time = time_points, n_cases = n_cases,
                     n_controls = n_ctrl, used = keep)
  time_points <- time_points[keep]
  if (length(time_points) < 3L) {
    stop("Fewer than 3 feasible time points; relax 'min_events'/",
         "'min_controls' or supply 'time_points'.", call. = FALSE)
  }
  n_times <- length(time_points)
  
  # ---- markers --------------------------------------------------------
  get_marker <- function(lrn, label) {
    pr <- tryCatch(lrn$predict(task), error = function(e) {
      stop("Prediction failed for '", label, "': ", conditionMessage(e),
           call. = FALSE)
    })
    mk <- pr$crank
    if (is.null(mk) || !is.numeric(mk)) {
      stop("Learner '", label, "' returned no numeric 'crank'.", call. = FALSE)
    }
    mk <- as.numeric(mk)
    if (length(mk) != n || any(!is.finite(mk)) || length(unique(mk)) < 2L) {
      stop("Learner '", label, "' returned invalid or constant risk scores.",
           call. = FALSE)
    }
    mk
  }
  markers <- Map(get_marker, learners, model_names)
  
  # ---- point estimates (same call as plot_tdROC_comparison) -----------
  point <- lapply(markers, .td_auc_cd, time = time, status = status,
                  times = time_points)
  bad <- model_names[vapply(point, function(v) all(!is.finite(v)), logical(1L))]
  if (length(bad)) {
    stop("No valid AUC could be estimated for: ", paste(bad, collapse = ", "),
         call. = FALSE)
  }
  
  # ---- bootstrap (same resample for all models) -----------------------
  lower <- upper <- n_valid <- NULL
  boot <- NULL
  if (n_boot > 0L) {
    had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had) old <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
      if (had) assign(".Random.seed", old, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    if (!is.null(seed)) set.seed(as.integer(seed))
    
    boot <- lapply(seq_len(n_models),
                   function(i) matrix(NA_real_, n_boot, n_times))
    for (b in seq_len(n_boot)) {
      idx <- sample.int(n, n, replace = TRUE)
      for (i in seq_len(n_models)) {
        boot[[i]][b, ] <- .td_auc_cd(markers[[i]][idx], time[idx],
                                     status[idx], time_points)
      }
    }
  }
  
  alpha <- 1 - conf_level
  rows <- lapply(seq_len(n_models), function(i) {
    lo <- up <- rep(NA_real_, n_times)
    nv <- rep(NA_integer_, n_times)
    if (!is.null(boot)) {
      for (j in seq_len(n_times)) {
        v <- boot[[i]][, j]
        v <- v[is.finite(v)]
        nv[j] <- length(v)
        if (length(v) >= min_boot_valid) {
          q <- stats::quantile(v, c(alpha / 2, 1 - alpha / 2),
                               names = FALSE, type = 6)
          lo[j] <- q[1L]
          up[j] <- q[2L]
        }
      }
    }
    data.frame(Model = model_names[i], Time = time_points,
               AUC = point[[i]], Lower = lo, Upper = up, N_boot_valid = nv,
               stringsAsFactors = FALSE)
  })
  auc_data <- do.call(rbind, rows)
  rownames(auc_data) <- NULL
  auc_data$Model <- factor(auc_data$Model, levels = model_names)
  
  # ---- plot -----------------------------------------------------------
  has_ci <- any(is.finite(auc_data$Lower))
  if (is.null(y_limits)) {
    v <- c(0.5, auc_data$AUC, if (has_ci) c(auc_data$Lower, auc_data$Upper))
    v <- v[is.finite(v)]
    y_limits <- c(max(0, floor(min(v) * 20) / 20),
                  min(1, ceiling(max(v) * 20) / 20))
  }
  
  p <- ggplot2::ggplot(auc_data,
                       ggplot2::aes(x = Time, y = AUC, color = Model,
                                    fill = Model, group = Model)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed",
                        color = "grey60", linewidth = 0.45)
  if (has_ci) {
    p <- p + ggplot2::geom_ribbon(
      ggplot2::aes(ymin = Lower, ymax = Upper),
      alpha = 0.15, colour = NA, na.rm = TRUE)
  }
  p <- p +
    ggplot2::geom_line(linewidth = 0.9, na.rm = TRUE) +
    ggplot2::geom_point(size = 1.6, na.rm = TRUE) +
    ggplot2::coord_cartesian(ylim = y_limits) +
    ggplot2::labs(
      title = "Time-Dependent AUC (Cumulative/Dynamic)",
      subtitle = paste0(
        "timeROC, marginal Kaplan-Meier IPCW",
        if (has_ci) sprintf("; pointwise bootstrap %g%% percentile CI",
                            100 * conf_level)),
      x = "Follow-up Time", y = "Time-Dependent AUC",
      caption = paste0("Dashed line: AUC = 0.5. Higher risk scores must ",
                       "indicate higher event risk for all models.")) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(size = 9, hjust = 0.5,
                                            color = "grey35"),
      plot.caption = ggplot2::element_text(size = 8, color = "grey40",
                                           hjust = 0),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = if (n_models > 1L) "right" else "none")
  
  # ---- save -----------------------------------------------------------
  output_file <- NULL
  if (isTRUE(save_plot)) {
    if (is.null(save_dir)) save_dir <- getwd()
    if (!dir.exists(save_dir)) {
      dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
    }
    output_file <- file.path(save_dir, file_name)
    ggplot2::ggsave(output_file, p, width = width, height = height,
                    units = "in", device = "pdf")
  }
  
  res <- list(
    plot = p,
    data = auc_data,
    diagnostics = list(
      n = n, n_events = sum(status == 1), n_censored = sum(status == 0),
      model_names = model_names, time_points = time_points,
      time_point_feasibility = feas, weighting = "marginal",
      estimand = "cumulative/dynamic AUC (cases T <= t, controls T > t)",
      n_boot = n_boot, conf_level = conf_level,
      min_boot_valid = min_boot_valid, output_file = output_file)
  )
  class(res) <- c("surv_auc_curve", "list")
  res
}

# Shared estimator: identical call to the one in plot_tdROC_comparison().
.td_auc_cd <- function(marker, time, status, times) {
  out <- rep(NA_real_, length(times))
  res <- tryCatch(
    suppressWarnings(timeROC::timeROC(
      T = time, delta = status, marker = marker, cause = 1,
      weighting = "marginal", times = times, ROC = FALSE, iid = FALSE)),
    error = function(e) NULL)
  if (is.null(res) || is.null(res$AUC) || is.null(res$times)) return(out)
  auc <- as.numeric(res$AUC)
  rt <- as.numeric(res$times)
  if (length(auc) != length(rt)) return(out)
  for (j in seq_along(times)) {
    d <- abs(rt - times[j])
    if (!length(d) || all(!is.finite(d))) next
    k <- which.min(d)
    if (d[k] <= sqrt(.Machine$double.eps) * max(1, abs(times[j])) &&
        is.finite(auc[k]) && auc[k] >= 0 && auc[k] <= 1) {
      out[j] <- auc[k]
    }
  }
  out
}


# ======================================================================
# Incident/dynamic AUC curve (risksetROC) 
# ======================================================================

#' Incident/Dynamic AUC Curve (risksetROC)
#'
#' The earlier continuous time-dependent AUC function, restored under an
#' explicit name. Estimates the incident/dynamic AUC(t) (cases: events at
#' time t; controls: subjects still at risk after t) at every event time with
#' \code{risksetROC::risksetAUC()}. This is a DIFFERENT estimand from
#' \code{surv_plot_auc_cum_curve()} (cumulative/dynamic, timeROC); values
#' are not expected to agree.
#'
#' With \code{method = "Cox"}  the estimate relies on a
#' proportional-hazards model of the marker, so for non-PH learners it
#' reflects Cox-implied discrimination of the risk score. No confidence
#' band is provided. Higher risk score must mean higher event risk.
#'
#' Changes relative to the earlier version: the learner is not modified
#' (a clone is used for the \code{lp} fallback); no printing inside the
#' function; \code{tmax_prop} and \code{method} are arguments; the y-axis is
#' no longer silently clipped to 0.4-1 (default \code{y_limits = NULL}: data
#' range including 0.5); and the subtitle reports risksetROC's own
#' event-density-weighted integrated AUC (\code{Cindex}) rather than the
#' unweighted mean of AUC over event times.
#'
#' @param learner Trained mlr3 survival learner with \code{crank} (or
#'   \code{lp}) predictions.
#' @param object A \code{TaskSurv} or \code{PrognosiX} object.
#' @param tmax_prop Upper evaluation limit as a proportion of the maximum
#'   follow-up time (earlier fixed value: 0.95). Tail estimates with a small
#'   risk set are unstable; smaller values (e.g. 0.8) are safer.
#' @param method \code{"Cox"}, \code{"LocalCox"} or \code{"Schoenfeld"},
#'   passed to \code{risksetROC::risksetAUC()}.
#' @param y_limits NULL or two increasing numbers.
#'
#' @return A \code{ggplot} object with attributes \code{"auc_data"}
#'   (\code{times}, \code{tAUC}) and \code{"integrated_auc"}. NULL (with a
#'   warning) if no finite AUC is produced.
#' @export
surv_plot_auc_inc_curve <- function(
    learner,
    object,
    tmax_prop = 0.95,
    method = c("Cox", "LocalCox", "Schoenfeld"),
    y_limits = NULL
) {
  method <- match.arg(method)
  if (!requireNamespace("risksetROC", quietly = TRUE)) {
    stop("Package 'risksetROC' is required.", call. = FALSE)
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.", call. = FALSE)
  }
  if (!is.numeric(tmax_prop) || length(tmax_prop) != 1L ||
      !is.finite(tmax_prop) || tmax_prop <= 0 || tmax_prop > 1) {
    stop("'tmax_prop' must be a number in (0, 1].", call. = FALSE)
  }
  if (!is.null(y_limits) &&
      (!is.numeric(y_limits) || length(y_limits) != 2L ||
       y_limits[1L] >= y_limits[2L])) {
    stop("'y_limits' must be NULL or two increasing numbers.", call. = FALSE)
  }
  
  task <- surv_extract_task(object)
  data <- as.data.frame(task$data())
  
  # ---- risk marker (learner is never modified) ------------------------
  lrn <- learner
  if (!("crank" %in% learner$predict_types)) {
    if ("lp" %in% learner$predict_types) {
      if (is.function(learner$clone)) lrn <- learner$clone(deep = TRUE)
      lrn$predict_type <- "lp"
    } else {
      stop("Learner must support 'crank' or 'lp' predictions.",
           call. = FALSE)
    }
  }
  pred <- lrn$predict(task)
  marker <- if (!is.null(pred$crank)) pred$crank else pred$lp
  marker <- as.numeric(marker)
  
  tn <- task$target_names
  time <- as.numeric(data[[tn[1L]]])
  status <- as.integer(data[[tn[2L]]])
  
  if (length(time) < 10L) {
    stop("Too few observations for time-dependent AUC analysis.",
         call. = FALSE)
  }
  if (sum(status == 1L) < 3L) {
    stop("Too few observed events for time-dependent AUC analysis.",
         call. = FALSE)
  }
  if (anyNA(time) || any(!is.finite(time)) || any(time <= 0)) {
    stop("Invalid survival time for time-dependent AUC analysis.",
         call. = FALSE)
  }
  if (length(marker) != length(time) || any(!is.finite(marker)) ||
      length(unique(marker)) < 2L) {
    stop("The learner returned invalid or constant risk scores.",
         call. = FALSE)
  }
  
  message("IMPORTANT: higher risk score must indicate higher event risk; ",
          "direction is not checked or harmonised.")
  message("[*] Calculating incident/dynamic AUC across event times...")
  
  out <- risksetROC::risksetAUC(
    Stime = time, status = status, marker = marker,
    tmax = max(time) * tmax_prop, method = method, plot = FALSE
  )
  
  # Built directly from risksetAUC output (utimes are truncated at tmax, so
  # matching against the original event times would silently give NAs).
  auc_df <- data.frame(times = out$utimes, tAUC = out$AUC)
  auc_df <- auc_df[is.finite(auc_df$tAUC), , drop = FALSE]
  if (nrow(auc_df) == 0L) {
    warning("No finite AUC values produced; returning NULL.", call. = FALSE)
    return(NULL)
  }
  iauc <- if (!is.null(out$Cindex)) as.numeric(out$Cindex) else NA_real_
  
  if (is.null(y_limits)) {
    v <- c(0.5, auc_df$tAUC)
    y_limits <- c(max(0, floor(min(v) * 20) / 20),
                  min(1, ceiling(max(v) * 20) / 20))
  }
  
  model_id <- tryCatch(learner$id, error = function(e) NULL)
  if (!is.character(model_id) || length(model_id) != 1L) model_id <- "model"
  
  p <- ggplot2::ggplot(auc_df, ggplot2::aes(x = times, y = tAUC)) +
    ggplot2::geom_step(direction = "vh", color = "#2C3E50", linewidth = 1) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = 0.5, ymax = tAUC),
                         fill = "#3498DB", alpha = 0.1) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed",
                        color = "red") +
    ggplot2::labs(
      x = "Evaluation Time Points",
      y = "AUC",
      title = "Time-Dependent AUC (Incident/Dynamic)",
      subtitle = sprintf("Model: %s | method: %s | Integrated AUC: %.3f",
                         model_id, method, iauc)
    ) +
    ggplot2::coord_cartesian(ylim = y_limits)
  
  if (requireNamespace("ggprism", quietly = TRUE)) {
    p <- p + ggprism::theme_prism()
  } else {
    p <- p + ggplot2::theme_minimal()
  }
  
  attr(p, "auc_data") <- auc_df
  attr(p, "integrated_auc") <- iauc
  p
}



#' Univariate Cox Filtering with Support for Clinical Metadata
#'
#' Performs univariate Cox regression on each feature (or clinical variable) and
#' selects those with p‑value below a threshold. When a \code{PrognosiX} object
#' is given, both \code{survival.data} and \code{info.data} are merged to allow
#' filtering on clinical variables.
#'
#' @param object A \code{PrognosiX} or \code{TaskSurv} object, or a data frame.
#' @param p_threshold Numeric; p‑value cutoff (default 0.05).
#' @param features Character vector of feature names to test. If \code{NULL},
#'   all numeric columns (plus any specified clinical variables) are used.
#' @param include_clinical Logical; if \code{TRUE} and \code{object} is
#'   \code{PrognosiX}, also test all columns in \code{info.data} except
#'   \code{time} and \code{status}. Default \code{FALSE}.
#'
#' @return A list with components:
#'   \item{task}{A \code{TaskSurv} object containing only significant features.}
#'   \item{table}{Data frame of univariate results for all tested variables.}
#'   \item{plot}{A ggplot object showing -log10(p) for each variable.}
#' @export
#' @examples
#' \dontrun{
#' veteran <- survival::veteran
#' task <- surv_create_surv_task(veteran, "time", "status")
#' uni <- surv_filter_features_clinical(task, p_threshold = 0.1)
#' }
surv_filter_features_clinical <- function(object,
                                          p_threshold = 0.05,
                                          features = NULL,
                                          include_clinical = FALSE) {
  
  message("[*] Starting Feature Selection: Univariate Cox Filtering...")
  
  # ---- 1. Extract data ----
  if (inherits(object, "PrognosiX")) {
    surv_df <- as.data.frame(object@survival.data)
    info_df <- as.data.frame(object@info.data)
    # Merge by row names
    common <- intersect(rownames(surv_df), rownames(info_df))
    if (length(common) == 0) stop("No matching rows between survival.data and info.data.")
    surv_df <- surv_df[common, , drop = FALSE]
    info_df <- info_df[common, , drop = FALSE]
    # Combine, but avoid duplicating time/status if already in info
    # Remove time/status columns from info if they are already in surv_df
    time_col <- object@time_col %||% "time"
    status_col <- object@status_col %||% "status"
    # The label must not be merged in as a candidate feature: a 0/1-coded group
    # column would be picked up by the univariate Cox scan below and reported as
    # a prognostic marker. Drop it along with time/status.
    group_col <- tryCatch(object@group_col, error = function(e) NULL)
    drop_cols <- c(time_col, status_col, if (!is.null(group_col)) group_col)
    info_cols <- setdiff(colnames(info_df), drop_cols)
    data <- cbind(surv_df, info_df[, info_cols, drop = FALSE])
    target_time <- time_col
    target_status <- status_col
  } else if (inherits(object, "TaskSurv")) {
    data <- as.data.frame(object$data())
    target_time <- object$target_names[1]
    target_status <- object$target_names[2]
  } else if (is.data.frame(object)) {
    data <- object
    target_time <- "time"
    target_status <- "status"
  } else {
    stop("object must be a PrognosiX, TaskSurv, or data.frame.")
  }
  
  # Determine candidate features
  all_cols <- colnames(data)
  # The label is never a candidate feature, regardless of how `data` was built.
  label_col <- tryCatch(object@group_col, error = function(e) NULL)
  exclude_from_features <- c(target_time, target_status,
                             if (!is.null(label_col)) label_col)
  if (is.null(features)) {
    # Use all numeric columns except time/status
    numeric_cols <- names(which(sapply(data, is.numeric)))
    features <- setdiff(numeric_cols, exclude_from_features)
    if (include_clinical && inherits(object, "PrognosiX")) {
      # Also include all columns from info.data (non-numeric allowed)
      clinical_vars <- setdiff(colnames(info_df),
                               c(target_time, target_status,
                                 if (!is.null(label_col)) label_col,
                                 features))
      # Convert character/factor to numeric? We'll test as-is; coxph can handle factors.
      features <- c(features, clinical_vars)
    }
  }
  
  # Remove any that are not in data
  features <- intersect(features, colnames(data))
  if (length(features) == 0) stop("No valid features to test.")
  
  # ---- 2. Run univariate Cox ----
  unv_results <- list()
  for (feat in features) {
    formula_str <- sprintf("survival::Surv(%s, %s) ~ %s", target_time, target_status, feat)
    fit <- tryCatch({
      survival::coxph(as.formula(formula_str), data = data)
    }, error = function(e) NULL)
    if (!is.null(fit)) {
      s <- summary(fit)
      p_val <- s$coefficients[1, "Pr(>|z|)"]
      unv_results[[feat]] <- data.frame(
        Feature = feat,
        HR = s$conf.int[1, "exp(coef)"],
        P_Value = p_val,
        Lower_CI = s$conf.int[1, "lower .95"],
        Upper_CI = s$conf.int[1, "upper .95"],
        stringsAsFactors = FALSE
      )
    }
  }
  unv_df <- do.call(rbind, unv_results)
  
  # ---- 3. Select significant features ----
  significant_feats <- unv_df$Feature[unv_df$P_Value < p_threshold]
  message(sprintf("  [[OK]] Univariate filter: %d -> %d features", length(features), length(significant_feats)))
  
  # ---- 4. Create filtered task if object is a TaskSurv or PrognosiX ----
  if (inherits(object, "PrognosiX") || inherits(object, "TaskSurv")) {
    # We need to produce a new TaskSurv with only significant features
    # For PrognosiX, we can create a temporary data frame
    if (inherits(object, "PrognosiX")) {
      # Use the merged data (surv_df only) but keep only significant features
      surv_data <- object@survival.data
      # We need to select columns from surv_data (which has all features and time/status)
      # But time/status are not in features, we keep them
      keep_cols <- c(target_time, target_status, significant_feats)
      keep_cols <- intersect(keep_cols, colnames(surv_data))
      new_surv <- surv_data[, keep_cols, drop = FALSE]
      # Create a new PrognosiX? Better to return the task directly.
      task <- surv_create_surv_task(new_surv, target_time, target_status)
    } else {
      task <- object$clone()$select(significant_feats)
    }
  } else {
    task <- NULL
  }
  
  # ---- 5. Plot ----
  p <- ggplot2::ggplot(unv_df, ggplot2::aes(x = stats::reorder(Feature, -P_Value), y = -log10(P_Value))) +
    ggplot2::geom_segment(ggplot2::aes(xend = Feature, yend = 0), color = "grey") +
    ggplot2::geom_point(ggplot2::aes(color = P_Value < p_threshold), size = 3) +
    ggplot2::geom_hline(yintercept = -log10(p_threshold), linetype = "dashed", color = "red") +
    ggplot2::coord_flip() +
    ggplot2::labs(title = "Univariate Feature Filtering", y = "-log10(P-value)", x = "Features") +
    ggprism::theme_prism()
  
  print(p)
  
  return(list(task = task, table = unv_df, plot = p))
}


# ==============================================================================
# 12. Pipeline Helper Functions
# ==============================================================================

#' Check Data Quality for Survival Analysis
#' @param data Data frame to check
#' @param time_col Time column name
#' @param event_col Event/status column name
#' @return Invisible NULL, stops on error
#' @keywords internal
check_data_quality <- function(data, time_col, event_col) {
  # Check if data is a data frame
  if (!is.data.frame(data)) {
    stop("train_data must be a data frame.")
  }
  
  # Check required columns exist
  if (!time_col %in% colnames(data)) {
    stop(sprintf("Time column '%s' not found in data.", time_col))
  }
  if (!event_col %in% colnames(data)) {
    stop(sprintf("Event column '%s' not found in data.", event_col))
  }
  
  # Check for missing values in target columns
  time_missing <- sum(is.na(data[[time_col]]))
  event_missing <- sum(is.na(data[[event_col]]))
  
  if (time_missing > 0) {
    warning(sprintf("Time column has %d missing values.", time_missing))
  }
  if (event_missing > 0) {
    warning(sprintf("Event column has %d missing values.", event_missing))
  }
  
  # Check time is numeric
  if (!is.numeric(data[[time_col]])) {
    stop("Time column must be numeric.")
  }
  
  # Check event is binary (0/1)
  event_vals <- unique(na.omit(data[[event_col]]))
  if (!all(event_vals %in% c(0, 1))) {
    warning("Event column should be binary (0/1). Found values: ", paste(event_vals, collapse = ", "))
  }
  
  # Check for non-finite times
  non_finite <- sum(!is.finite(data[[time_col]]))
  if (non_finite > 0) {
    stop(sprintf("Time column has %d non-finite values (Inf, -Inf, or NaN).", non_finite))
  }
  
  # Check for negative times
  neg_times <- sum(data[[time_col]] < 0, na.rm = TRUE)
  if (neg_times > 0) {
    warning(sprintf("Time column has %d negative values.", neg_times))
  }
  
  # Check censoring rate
  event_rate <- mean(data[[event_col]] == 1, na.rm = TRUE)
  if (event_rate < 0.05) {
    warning(sprintf("Very low event rate (%.1f%%). Model may be unstable.", event_rate * 100))
  }
  if (event_rate > 0.95) {
    warning(sprintf("Very high event rate (%.1f%%). Check data coding.", event_rate * 100))
  }
  
  message(sprintf("[[OK]] Data quality check passed. N=%d, Events=%.1f%%", 
                  nrow(data), event_rate * 100))
  invisible(NULL)
}

#' Create Step Directory for Pipeline
#' @param base_dir Base output directory
#' @param step_num Step number
#' @param step_name Step name
#' @return Full path to created directory
#' @keywords internal
create_step_dir <- function(base_dir, step_num, step_name) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  dir_name <- sprintf("Step%02d_%s", step_num, step_name)
  full_path <- file.path(base_dir, dir_name)
  if (!dir.exists(full_path)) {
    dir.create(full_path, recursive = TRUE, showWarnings = FALSE)
  }
  message(sprintf("  -> Step %d: %s", step_num, step_name))
  return(full_path)
}


# ==============================================================================
# 13. Multi-Dataset Validation & Comparison Module
# ==============================================================================

#' Evaluate Model on a New Dataset (Validation/Test)
#' @param learner Trained mlr3 learner
#' @param test_data New data frame (validation/test set)
#' @param task_ref Reference task to ensure column consistency
#' @return Prediction object
#' @export
#' @examples
#' \dontrun{
#' veteran <- survival::veteran
#' task <- surv_create_surv_task(veteran, time_col = "time", event_col = "status")
#'
#' set.seed(1)
#' idx <- sample(seq_len(task$nrow), size = floor(0.7 * task$nrow))
#' train_task <- task$clone()$filter(idx)
#' val_data   <- as.data.frame(task$data())[setdiff(seq_len(task$nrow), idx), ]
#'
#' lrn <- surv_get_learner("surv.coxph", train_task)
#' lrn$train(train_task)
#'
#' res <- surv_predict_on_validation(lrn, val_data, train_task)
#' res$prediction$score(mlr3::msr("surv.cindex"))
#' }
surv_predict_on_validation <- function(learner, test_data, task_ref) {
  # Ensure the test data has the same structure/encoding as training data
  test_task <- surv_create_surv_task(
    data = test_data, 
    time_col = task_ref$target_names[1], 
    event_col = task_ref$target_names[2],
    id = "validation_set"
  )
  
  # Perform prediction
  pred <- learner$predict(test_task)
  return(list(task = test_task, prediction = pred))
}

#' Plot Comparison Time-dependent AUC (Train vs Validation)
#' @param learner Trained learner
#' @param train_task Training task
#' @param val_task Validation task
#' @return ggplot object
#' @export
surv_plot_comparison_auc <- function(learner, train_task, val_task) {
  .require_pkgs(c("risksetROC", "randomForestSRC", "c060"))
  if (!requireNamespace("risksetROC", quietly = TRUE)) stop("Please install 'risksetROC'")
  
  # Calculate for Training
  pred_train <- learner$predict(train_task)
  auc_train <- risksetROC::risksetAUC(
    Stime = train_task$data()[[train_task$target_names[1]]],
    status = train_task$data()[[train_task$target_names[2]]],
    marker = pred_train$crank,
    tmax = max(train_task$data()[[train_task$target_names[1]]]) * 0.9,
    plot = FALSE
  )
  
  # Calculate for Validation
  pred_val <- learner$predict(val_task)
  auc_val <- risksetROC::risksetAUC(
    Stime = val_task$data()[[val_task$target_names[1]]],
    status = val_task$data()[[val_task$target_names[2]]],
    marker = pred_val$crank,
    tmax = max(val_task$data()[[val_task$target_names[1]]]) * 0.9,
    plot = FALSE
  )
  
  # Combine Data
  df_train <- data.frame(Time = auc_train$utimes, AUC = auc_train$AUC, Group = "Training Set")
  df_val <- data.frame(Time = auc_val$utimes, AUC = auc_val$AUC, Group = "Validation Set")
  df_all <- rbind(df_train, df_val)
  
  p <- ggplot2::ggplot(df_all, ggplot2::aes(x = Time, y = AUC, color = Group)) +
    ggplot2::geom_step(size = 1) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey") +
    ggplot2::scale_color_manual(values = c("Training Set" = "#2980b9", "Validation Set" = "#e74c3c")) +
    ggplot2::labs(title = "Time-Dependent AUC Comparison", subtitle = learner$id) +
    ggprism::theme_prism()
  
  print(p)
  return(p)
}

#' Perform Multi-Method Feature Selection for Survival Analysis
#'
#' Performs nine survival feature-selection procedures independently and
#' combines successful results using union, intersection, or frequency.
#'
#' Random-number generation is controlled internally by a master seed.
#' Method-specific seeds are derived deterministically. The caller's
#' original RNG state is restored when the function exits.
#'
#' This version requires complete predictor data and does not impute
#' missing values.
#'
#' @param object A PrognosiX object or mlr3 TaskSurv object.
#' @param methods Character vector of feature-selection methods.
#' @param p_threshold Adjusted p-value threshold for univariate Cox.
#' @param p_adjust_method Multiple-testing correction method.
#' @param top_ratio Proportion retained by importance-based methods and Ridge.
#' @param combine Combination rule: union, intersection, or freq.
#' @param freq_cutoff Minimum number of successful methods required for freq.
#' @param glmnet_lambda Lambda selection: min or 1se.
#' @param verbose Print progress.
#' @param use_boruta Allow exploratory Boruta.
#' @param seed Master random seed.
#' @param nfolds Number of folds for cross-validation.
#' @param stability_reps Number of half-sample subsampling repetitions.
#' @param stability_cutoff Minimum feature selection frequency.
#' @param min_complete_fraction Retained for backward compatibility.
#'   Missing predictor values are not imputed in this version.
#' @param max_step_features Maximum candidate variables in stepwise Cox.
#' @param ntree Number of trees for Random Forest.
#' @param xgb_nrounds Number of boosting rounds for XGBoost.
#' @param xgb_eta Learning rate for XGBoost.
#' @param xgb_nthread Number of XGBoost threads.
#' @param boruta_max_runs Maximum Boruta iterations.
#' @param keep_results Retain complete fitted model objects.
#' @param keep_diagnostics Retain detailed method diagnostics.
#'
#' @return A PrognosiXFeatureSelection object.
#'
#' @details
#' Supported methods are uni_cox, lasso, ridge, enet, rf_imp, xgb_imp,
#' boruta, stepwise, and stab_sel.
#'
#' Failed or skipped methods are represented by NA in method_table.
#' Successfully executed methods selecting no features are represented by
#' FALSE for evaluated features.
#'
#' Boruta uses null-model Cox martingale residuals as an exploratory response;
#' it is not a native survival Boruta procedure.
#'
#' Stability selection is repeated half-sample subsampling with
#' cross-validated LASSO Cox regression. Frequencies are conditional on the
#' specified subsampling and tuning procedure and are not classical
#' error-controlled stability-selection probabilities.
#'
#' @export
surv_feature_selection_multi <- function(
    object,
    methods = c(
      "uni_cox", "lasso", "ridge", "enet",
      "rf_imp", "xgb_imp", "boruta", "stepwise", "stab_sel"
    ),
    p_threshold = 0.05,
    p_adjust_method = c("BH", "BY", "none"),
    top_ratio = 0.5,
    combine = c("union", "intersection", "freq"),
    freq_cutoff = 2L,
    glmnet_lambda = c("min", "1se"),
    verbose = TRUE,
    use_boruta = FALSE,
    seed = 2026L,
    nfolds = 5L,
    stability_reps = 50L,
    stability_cutoff = 0.60,
    min_complete_fraction = 0.50,
    max_step_features = 20L,
    ntree = 500L,
    xgb_nrounds = 100L,
    xgb_eta = 0.03,
    xgb_nthread = 1L,
    boruta_max_runs = 100L,
    keep_results = FALSE,
    keep_diagnostics = FALSE
) {
  
  # -----------------------------------------------------------------------
  # 1. Input validation
  # -----------------------------------------------------------------------
  
  supported_methods <- c(
    "uni_cox", "lasso", "ridge", "enet",
    "rf_imp", "xgb_imp", "boruta", "stepwise", "stab_sel"
  )
  
  combine <- match.arg(combine)
  p_adjust_method <- match.arg(p_adjust_method)
  glmnet_lambda <- match.arg(glmnet_lambda)
  
  if (!is.character(methods) ||
      length(methods) == 0L ||
      anyNA(methods) ||
      any(!nzchar(trimws(methods)))) {
    stop(
      "`methods` must be a non-empty character vector.",
      call. = FALSE
    )
  }
  
  methods <- unique(trimws(methods))
  
  unknown <- setdiff(methods, supported_methods)
  
  if (length(unknown)) {
    stop(
      "Unsupported methods: ",
      paste(unknown, collapse = ", "),
      call. = FALSE
    )
  }
  
  check_scalar <- function(
    x,
    name,
    lower = NULL,
    upper = NULL,
    integer = FALSE,
    open_lower = FALSE
  ) {
    
    ok <- is.numeric(x) &&
      length(x) == 1L &&
      !is.na(x) &&
      is.finite(x)
    
    if (ok && integer) {
      ok <- x == floor(x) &&
        x <= .Machine$integer.max
    }
    
    if (ok && !is.null(lower)) {
      ok <- if (open_lower) x > lower else x >= lower
    }
    
    if (ok && !is.null(upper)) {
      ok <- x <= upper
    }
    
    if (!ok) {
      stop("Invalid `", name, "`.", call. = FALSE)
    }
  }
  
  check_scalar(p_threshold, "p_threshold", 0, 1)
  
  if (p_threshold <= 0 || p_threshold >= 1) {
    stop(
      "`p_threshold` must be between 0 and 1.",
      call. = FALSE
    )
  }
  
  check_scalar(top_ratio, "top_ratio", 0, 1, open_lower = TRUE)
  check_scalar(freq_cutoff, "freq_cutoff", 1, integer = TRUE)
  check_scalar(seed, "seed", 0, .Machine$integer.max, integer = TRUE)
  check_scalar(nfolds, "nfolds", 3, integer = TRUE)
  check_scalar(stability_reps, "stability_reps", 10, integer = TRUE)
  check_scalar(stability_cutoff, "stability_cutoff", 0, 1,
               open_lower = TRUE)
  check_scalar(min_complete_fraction, "min_complete_fraction", 0, 1)
  check_scalar(max_step_features, "max_step_features", 1, integer = TRUE)
  check_scalar(ntree, "ntree", 50, integer = TRUE)
  check_scalar(xgb_nrounds, "xgb_nrounds", 1, integer = TRUE)
  check_scalar(xgb_eta, "xgb_eta", 0, 1, open_lower = TRUE)
  check_scalar(xgb_nthread, "xgb_nthread", 1, integer = TRUE)
  check_scalar(boruta_max_runs, "boruta_max_runs", 1, integer = TRUE)
  
  logical_args <- c(
    "verbose", "use_boruta", "keep_results", "keep_diagnostics"
  )
  
  for (arg in logical_args) {
    value <- get(arg)
    
    if (!is.logical(value) ||
        length(value) != 1L ||
        is.na(value)) {
      stop(
        "`", arg, "` must be TRUE or FALSE.",
        call. = FALSE
      )
    }
  }
  
  if ("boruta" %in% methods && !use_boruta) {
    warning(
      "`boruta` was requested but `use_boruta = FALSE`; ",
      "the method will be skipped.",
      call. = FALSE
    )
  }
  
  if (min_complete_fraction != 0.50) {
    warning(
      "`min_complete_fraction` is retained only for backward ",
      "compatibility. This version requires complete predictor data ",
      "and does not use this parameter for filtering or imputation.",
      call. = FALSE
    )
  }
  
  # -----------------------------------------------------------------------
  # 2. Preserve caller RNG state
  # -----------------------------------------------------------------------
  
  had_seed <- exists(
    ".Random.seed",
    envir = .GlobalEnv,
    inherits = FALSE
  )
  
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
  }
  
  on.exit({
    
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    
  }, add = TRUE)
  
  set.seed(as.integer(seed))
  
  derive_seed <- function(method, offset = 0L) {
    
    chars <- utf8ToInt(method)
    
    method_code <- sum(
      as.double(chars) * seq_along(chars)
    )
    
    modulus <- .Machine$integer.max - 1
    
    out <- (
      as.double(seed) +
        method_code * 1009 +
        as.double(offset) * 9176
    ) %% modulus
    
    as.integer(out + 1)
  }
  
  # -----------------------------------------------------------------------
  # 3. Extract TaskSurv
  # -----------------------------------------------------------------------
  
  if (inherits(object, "PrognosiX")) {
    
    if (!exists("surv_extract_task", mode = "function")) {
      stop(
        "`surv_extract_task()` is not available.",
        call. = FALSE
      )
    }
    
    task <- surv_extract_task(object)
    
  } else if (inherits(object, "TaskSurv")) {
    
    task <- object
    
  } else {
    
    stop(
      "`object` must be a PrognosiX or TaskSurv object.",
      call. = FALSE
    )
  }
  
  if (!inherits(task, "TaskSurv")) {
    stop(
      "The extracted object is not an mlr3 TaskSurv.",
      call. = FALSE
    )
  }
  
  dat <- as.data.frame(task$data())
  target_names <- task$target_names
  
  if (length(target_names) != 2L ||
      !all(target_names %in% names(dat))) {
    stop(
      "Expected exactly two survival target columns: time and event.",
      call. = FALSE
    )
  }
  
  time_var <- target_names[1L]
  event_var <- target_names[2L]
  
  time <- suppressWarnings(as.numeric(dat[[time_var]]))
  event_raw <- dat[[event_var]]
  
  if (is.logical(event_raw)) {
    event <- as.integer(event_raw)
  } else {
    event <- suppressWarnings(
      as.numeric(as.character(event_raw))
    )
  }
  
  if (anyNA(time) || any(!is.finite(time)) || any(time <= 0)) {
    stop(
      "Survival time must be finite, non-missing, and > 0.",
      call. = FALSE
    )
  }
  
  if (anyNA(event) || !all(event %in% c(0, 1))) {
    stop(
      "Event status must be coded as 0 = censored and 1 = event.",
      call. = FALSE
    )
  }
  
  event <- as.integer(event)
  
  if (sum(event == 1L) < 3L) {
    stop(
      "At least three observed events are required.",
      call. = FALSE
    )
  }
  
  if (sum(event == 0L) < 1L) {
    stop(
      "At least one censored observation is required.",
      call. = FALSE
    )
  }
  
  all_features <- as.character(task$feature_names)
  
  if (length(all_features) == 0L ||
      anyNA(all_features) ||
      any(!nzchar(all_features)) ||
      anyDuplicated(all_features)) {
    stop(
      "Invalid or duplicated candidate feature names.",
      call. = FALSE
    )
  }
  
  if (!all(all_features %in% names(dat))) {
    stop(
      "Some candidate features are absent from task data.",
      call. = FALSE
    )
  }
  
  if (nrow(dat) != length(time) ||
      length(event) != length(time)) {
    stop(
      "Inconsistent task data dimensions.",
      call. = FALSE
    )
  }
  
  # Formula-based methods use backtick-quoted feature names.
  # Reject embedded backticks to avoid ambiguous formula parsing.
  if (any(grepl("`", all_features, fixed = TRUE))) {
    stop(
      "Feature names containing backticks (`) are not supported.",
      call. = FALSE
    )
  }
  
  # -----------------------------------------------------------------------
  # 4. Preprocessing: complete data only
  # -----------------------------------------------------------------------
  
  xdat <- dat[, all_features, drop = FALSE]
  
  for (nm in names(xdat)) {
    
    z <- xdat[[nm]]
    
    if (inherits(z, c("Date", "POSIXct", "POSIXlt"))) {
      stop(
        "Date/time feature `", nm,
        "` must be transformed before feature selection.",
        call. = FALSE
      )
    }
    
    if (is.character(z) || is.logical(z)) {
      z <- factor(z)
    }
    
    if (is.numeric(z) || is.integer(z)) {
      if (any(!is.finite(z))) {
        stop(
          "Feature `", nm, "` contains non-finite values.",
          call. = FALSE
        )
      }
    }
    
    if (anyNA(z)) {
      stop(
        "Feature `", nm,
        "` contains missing values. This version requires ",
        "complete predictor data.",
        call. = FALSE
      )
    }
    
    if (!(is.numeric(z) || is.integer(z) || is.factor(z))) {
      stop(
        "Unsupported feature class for `", nm, "`: ",
        paste(class(z), collapse = "/"),
        call. = FALSE
      )
    }
    
    if (is.factor(z)) {
      z <- droplevels(z)
    }
    
    xdat[[nm]] <- z
  }
  
  observed_fraction <- vapply(
    xdat,
    function(z) mean(!is.na(z)),
    numeric(1)
  )
  
  n_unique <- vapply(
    xdat,
    function(z) length(unique(z)),
    integer(1)
  )
  
  usable <- names(n_unique)[n_unique > 1L]
  
  if (!length(usable)) {
    stop(
      "All candidate features are constant.",
      call. = FALSE
    )
  }
  
  xdat <- xdat[, usable, drop = FALSE]
  
  if (anyNA(xdat)) {
    stop(
      "Missing values remain in predictor data.",
      call. = FALSE
    )
  }
  
  n <- nrow(xdat)
  p <- ncol(xdat)
  
  if (verbose) {
    cat(
      "\n[Multi-Method Feature Selection]\n",
      "Samples: ", n, "\n",
      "Observed events: ", sum(event), "\n",
      "Original features: ", length(all_features), "\n",
      "Usable features: ", p, "\n",
      "Master seed: ", seed, "\n",
      "Methods: ", paste(methods, collapse = ", "), "\n",
      "Combination: ", combine, "\n\n",
      sep = ""
    )
  }
  
  surv_y <- survival::Surv(time, event)
  
  # -----------------------------------------------------------------------
  # 5. Shared model matrix and original-feature mapping
  # -----------------------------------------------------------------------
  
  mm_full <- stats::model.matrix(
    ~ .,
    data = xdat,
    na.action = stats::na.fail
  )
  
  assign_full <- attr(mm_full, "assign")
  
  if (is.null(assign_full) ||
      length(assign_full) != ncol(mm_full)) {
    stop(
      "Invalid model.matrix 'assign' attribute.",
      call. = FALSE
    )
  }
  
  term_labels <- attr(
    stats::terms(~ ., data = xdat),
    "term.labels"
  )
  
  if (is.null(term_labels) || !length(term_labels)) {
    stop(
      "No predictor terms found in the model matrix.",
      call. = FALSE
    )
  }
  
  keep_columns <- colnames(mm_full) != "(Intercept)"
  
  mm <- mm_full[, keep_columns, drop = FALSE]
  mm_assign <- assign_full[keep_columns]
  
  if (ncol(mm) == 0L ||
      any(!is.finite(mm)) ||
      length(mm_assign) != ncol(mm)) {
    stop(
      "Invalid model matrix after preprocessing.",
      call. = FALSE
    )
  }
  
  if (anyNA(mm_assign) ||
      any(mm_assign < 1L) ||
      any(mm_assign > length(term_labels))) {
    stop(
      "Invalid model-matrix term assignments.",
      call. = FALSE
    )
  }
  
  mapped_features <- term_labels[mm_assign]
  
  mapped_features <- gsub(
    "`", "", mapped_features, fixed = TRUE
  )
  
  names(mapped_features) <- colnames(mm)
  
  if (anyNA(mapped_features) ||
      any(!mapped_features %in% usable)) {
    stop(
      "Unable to map model-matrix columns to original features.",
      call. = FALSE
    )
  }
  
  mm_to_feature <- function(cols) {
    
    if (length(cols) == 0L) {
      return(character(0))
    }
    
    idx <- match(cols, colnames(mm))
    
    if (anyNA(idx)) {
      stop(
        "Some model-matrix columns cannot be mapped.",
        call. = FALSE
      )
    }
    
    out <- unname(mapped_features[idx])
    
    if (anyNA(out) || any(!out %in% usable)) {
      stop(
        "Invalid model-matrix feature mapping.",
        call. = FALSE
      )
    }
    
    as.character(out)
  }
  
  expanded_feature_map <- mapped_features
  
  if (!identical(names(expanded_feature_map), colnames(mm))) {
    stop(
      "Expanded feature mapping is inconsistent.",
      call. = FALSE
    )
  }
  
  # -----------------------------------------------------------------------
  # 6. Shared helpers
  # -----------------------------------------------------------------------
  
  keep_top <- function(v, ratio = top_ratio) {
    
    if (is.null(v) || !is.numeric(v) || is.null(names(v))) {
      stop(
        "Importance must be a named numeric vector.",
        call. = FALSE
      )
    }
    
    nm <- names(v)
    
    ok <- is.finite(v) &
      !is.na(nm) &
      nzchar(nm)
    
    v <- v[ok]
    
    if (!length(v)) {
      return(character(0))
    }
    
    # Keep the largest score if duplicate names occur.
    v <- tapply(v, names(v), max)
    v <- sort(v, decreasing = TRUE)
    
    k <- max(1L, ceiling(length(v) * ratio))
    
    names(v)[seq_len(min(k, length(v)))]
  }
  
  keep_positive_importance <- function(v, ratio = top_ratio) {
    
    if (is.null(v) || !is.numeric(v) || is.null(names(v))) {
      stop(
        "Importance must be a named numeric vector.",
        call. = FALSE
      )
    }
    
    nm <- names(v)
    
    ok <- is.finite(v) &
      !is.na(nm) &
      nzchar(nm) &
      v > 0
    
    v <- v[ok]
    
    if (!length(v)) {
      return(character(0))
    }
    
    # Keep the largest positive score if duplicate names occur.
    v <- tapply(v, names(v), max)
    v <- sort(v, decreasing = TRUE)
    
    k <- max(1L, ceiling(length(v) * ratio))
    
    names(v)[seq_len(min(k, length(v)))]
  }
  
  aggregate_coefficients <- function(b) {
    
    b <- as.matrix(b)
    
    if (ncol(b) != 1L) {
      stop(
        "Unexpected coefficient matrix dimensions.",
        call. = FALSE
      )
    }
    
    vals <- as.numeric(b[, 1L])
    names(vals) <- rownames(b)
    
    valid <- is.finite(vals) &
      !is.na(names(vals)) &
      nzchar(names(vals))
    
    vals <- vals[valid]
    
    out <- stats::setNames(rep(0, length(usable)), usable)
    
    mapped <- expanded_feature_map[names(vals)]
    
    for (nm in usable) {
      
      z <- vals[!is.na(mapped) & mapped == nm]
      
      if (length(z)) {
        # L2 aggregation across dummy coefficients for one original feature.
        out[nm] <- sqrt(sum(z^2))
      }
    }
    
    out
  }
  
  # -----------------------------------------------------------------------
  # 7. Shared CV folds for glmnet
  # -----------------------------------------------------------------------
  
  min_group <- min(
    sum(event == 1L),
    sum(event == 0L)
  )
  
  cv_k <- min(as.integer(nfolds), min_group)
  
  common_foldid <- NULL
  
  if (cv_k >= 3L) {
    
    set.seed(derive_seed("glmnet_cv"))
    
    common_foldid <- integer(length(event))
    
    for (g in c(0L, 1L)) {
      
      ii <- which(event == g)
      
      common_foldid[ii] <- sample(
        rep(seq_len(cv_k), length.out = length(ii))
      )
    }
    
  } else if (any(methods %in% c("lasso", "ridge", "enet", "stab_sel"))) {
    
    warning(
      "Insufficient observations in one outcome group ",
      "for at least 3-fold CV. CV-based methods may fail.",
      call. = FALSE
    )
  }
  
  fit_cv_glmnet <- function(
    alpha,
    x = mm,
    y = surv_y,
    foldid = common_foldid
  ) {
    
    if (!requireNamespace("glmnet", quietly = TRUE)) {
      stop("Package 'glmnet' is required.", call. = FALSE)
    }
    
    if (is.null(foldid) || length(foldid) != nrow(x)) {
      stop(
        "Insufficient observations or invalid CV fold assignment.",
        call. = FALSE
      )
    }
    
    glmnet::cv.glmnet(
      x = x,
      y = y,
      family = "cox",
      alpha = alpha,
      nfolds = length(unique(foldid)),
      foldid = foldid,
      standardize = TRUE,
      type.measure = "deviance"
    )
  }
  
  selected_glmnet_features <- function(
    fit,
    lambda = glmnet_lambda
  ) {
    
    lambda_name <- paste0("lambda.", lambda)
    
    b <- as.matrix(
      stats::coef(fit, s = lambda_name)
    )
    
    selected_cols <- rownames(b)[
      is.finite(b[, 1L]) & abs(b[, 1L]) > 0
    ]
    
    selected_cols <- intersect(selected_cols, colnames(mm))
    
    list(
      selected = unique(mm_to_feature(selected_cols)),
      coefficients = b,
      lambda_used = lambda_name,
      nonzero_coefficients = length(selected_cols)
    )
  }
  
  # -----------------------------------------------------------------------
  # 8. Method runners
  # -----------------------------------------------------------------------
  
  runners <- list()
  
  # 8.1 Univariate Cox regression
  
  runners$uni_cox <- function() {
    
    pvals <- stats::setNames(rep(NA_real_, p), usable)
    details <- vector("list", p)
    
    dd <- xdat
    dd$.time <- time
    dd$.event <- event
    
    null_fit <- survival::coxph(
      survival::Surv(.time, .event) ~ 1,
      data = dd,
      ties = "efron"
    )
    
    ll0 <- as.numeric(stats::logLik(null_fit))
    df0 <- attr(stats::logLik(null_fit), "df")
    
    for (j in seq_along(usable)) {
      
      nm <- usable[j]
      
      ans <- tryCatch({
        
        f <- stats::as.formula(
          paste0(
            "survival::Surv(.time, .event) ~ `",
            nm,
            "`"
          )
        )
        
        fit <- survival::coxph(
          f,
          data = dd,
          ties = "efron",
          x = TRUE
        )
        
        ll1 <- as.numeric(stats::logLik(fit))
        df1 <- attr(stats::logLik(fit), "df")
        df <- df1 - df0
        
        if (!is.finite(ll0) ||
            !is.finite(ll1) ||
            !is.finite(df) ||
            df <= 0) {
          stop("Invalid likelihood-ratio statistic.")
        }
        
        lr <- max(0, 2 * (ll1 - ll0))
        
        pv <- stats::pchisq(
          lr,
          df = df,
          lower.tail = FALSE
        )
        
        if (!is.finite(pv)) {
          stop("Invalid Cox p-value.")
        }
        
        list(p = pv, model = fit, error = NA_character_)
        
      }, error = function(e) {
        
        list(
          p = NA_real_,
          model = NULL,
          error = conditionMessage(e)
        )
      })
      
      pvals[j] <- ans$p
      details[[j]] <- ans
    }
    
    p_adjusted <- stats::p.adjust(
      pvals,
      method = p_adjust_method
    )
    
    selected <- names(p_adjusted)[
      !is.na(p_adjusted) & p_adjusted < p_threshold
    ]
    
    list(
      selected = selected,
      result = data.frame(
        Feature = names(pvals),
        P_value = as.numeric(pvals),
        P_adjusted = as.numeric(p_adjusted),
        stringsAsFactors = FALSE
      ),
      diagnostics = details
    )
  }
  
  # 8.2 LASSO Cox
  
  runners$lasso <- function() {
    
    fit <- fit_cv_glmnet(alpha = 1)
    out <- selected_glmnet_features(fit)
    
    list(
      selected = out$selected,
      result = fit,
      coefficients = out$coefficients,
      lambda_used = out$lambda_used,
      lambda_min = fit$lambda.min,
      lambda_1se = fit$lambda.1se,
      nonzero_coefficients = out$nonzero_coefficients
    )
  }
  
  # 8.3 Ridge Cox
  
  runners$ridge <- function() {
    
    fit <- fit_cv_glmnet(alpha = 0)
    
    b <- as.matrix(
      stats::coef(
        fit,
        s = paste0("lambda.", glmnet_lambda)
      )
    )
    
    feature_scores <- aggregate_coefficients(b)
    
    if (any(!is.finite(feature_scores))) {
      stop(
        "Ridge produced non-finite feature-level scores."
      )
    }
    
    if (!any(feature_scores > .Machine$double.eps)) {
      stop(
        "All Ridge feature-level scores are zero."
      )
    }
    
    list(
      selected = keep_top(feature_scores),
      result = fit,
      coefficients = b,
      feature_scores = feature_scores,
      lambda_used = paste0("lambda.", glmnet_lambda),
      lambda_min = fit$lambda.min,
      lambda_1se = fit$lambda.1se
    )
  }
  
  # 8.4 Elastic Net Cox
  
  runners$enet <- function() {
    
    fit <- fit_cv_glmnet(alpha = 0.5)
    out <- selected_glmnet_features(fit)
    
    list(
      selected = out$selected,
      result = fit,
      coefficients = out$coefficients,
      lambda_used = out$lambda_used,
      lambda_min = fit$lambda.min,
      lambda_1se = fit$lambda.1se,
      nonzero_coefficients = out$nonzero_coefficients
    )
  }
  
  # 8.5 Ranger permutation importance
  
  runners$rf_imp <- function() {
    
    if (!requireNamespace("ranger", quietly = TRUE)) {
      stop("Package 'ranger' is required.", call. = FALSE)
    }
    
    dd <- xdat
    dd$.time <- time
    dd$.event <- event
    
    fit <- ranger::ranger(
      survival::Surv(.time, .event) ~ .,
      data = dd,
      num.trees = as.integer(ntree),
      importance = "permutation",
      seed = derive_seed("rf_imp"),
      respect.unordered.factors = "order"
    )
    
    imp <- fit$variable.importance
    
    if (is.null(imp) || is.null(names(imp))) {
      stop(
        "Ranger returned no named variable importance."
      )
    }
    
    list(
      selected = keep_positive_importance(imp),
      result = fit,
      importance = imp
    )
  }
  
  # 8.6 XGBoost Cox importance
  
  runners$xgb_imp <- function() {
    
    if (!requireNamespace("xgboost", quietly = TRUE)) {
      stop("Package 'xgboost' is required.", call. = FALSE)
    }
    
    # Positive time = event; negative time = censored.
    label <- ifelse(event == 1L, time, -time)
    
    dtrain <- xgboost::xgb.DMatrix(
      data = mm,
      label = label
    )
    
    # The method-level set.seed() controls XGBoost randomness.
    # Do not pass params$seed: current R xgboost ignores it.
    fit <- xgboost::xgb.train(
      params = list(
        objective = "survival:cox",
        eval_metric = "cox-nloglik",
        eta = xgb_eta,
        max_depth = 3L,
        subsample = 0.8,
        colsample_bytree = 0.8,
        nthread = as.integer(xgb_nthread)
      ),
      data = dtrain,
      nrounds = as.integer(xgb_nrounds),
      verbose = 0
    )
    
    imp_df <- xgboost::xgb.importance(
      feature_names = colnames(mm),
      model = fit
    )
    
    if (is.null(imp_df) || nrow(imp_df) == 0L) {
      stop(
        "XGBoost returned no feature importance."
      )
    }
    
    expanded_imp <- stats::setNames(
      imp_df$Gain,
      imp_df$Feature
    )
    
    feature_imp <- stats::setNames(
      rep(0, length(usable)),
      usable
    )
    
    for (nm in usable) {
      
      cols <- names(expanded_feature_map)[
        expanded_feature_map == nm
      ]
      
      vals <- expanded_imp[
        intersect(names(expanded_imp), cols)
      ]
      
      # Gain is additive across dummy columns belonging to one feature.
      feature_imp[nm] <- if (length(vals)) {
        sum(vals, na.rm = TRUE)
      } else {
        0
      }
    }
    
    list(
      selected = keep_positive_importance(feature_imp),
      result = fit,
      importance = feature_imp,
      expanded_importance = imp_df
    )
  }
  
  # 8.7 Exploratory Boruta
  
  runners$boruta <- function() {
    
    if (!use_boruta) {
      stop(
        "Boruta disabled because use_boruta = FALSE.",
        call. = FALSE
      )
    }
    
    if (!requireNamespace("Boruta", quietly = TRUE)) {
      stop("Package 'Boruta' is required.", call. = FALSE)
    }
    
    set.seed(derive_seed("boruta"))
    
    null_fit <- survival::coxph(
      survival::Surv(time, event) ~ 1,
      ties = "efron"
    )
    
    martingale <- stats::residuals(
      null_fit,
      type = "martingale"
    )
    
    dd <- xdat
    dd$.martingale <- martingale
    
    fit <- Boruta::Boruta(
      .martingale ~ .,
      data = dd,
      doTrace = 0,
      maxRuns = as.integer(boruta_max_runs)
    )
    
    decision <- fit$finalDecision
    
    selected <- names(decision)[
      as.character(decision) == "Confirmed"
    ]
    
    list(
      selected = selected,
      result = fit,
      note = paste(
        "Exploratory Boruta on null Cox martingale residuals;",
        "not a native survival Boruta procedure."
      )
    )
  }
  
  # 8.8 Stepwise Cox regression
  
  runners$stepwise <- function() {
    
    uni <- runners$uni_cox()
    uni_tab <- uni$result
    
    uni_tab <- uni_tab[
      order(uni_tab$P_value, na.last = TRUE),
      ,
      drop = FALSE
    ]
    
    candidates <- uni_tab$Feature[
      !is.na(uni_tab$P_value)
    ]
    
    candidates <- head(
      candidates,
      as.integer(max_step_features)
    )
    
    if (!length(candidates)) {
      stop(
        "No candidate variables available for stepwise Cox."
      )
    }
    
    # Limit expanded model-matrix degrees of freedom.
    max_df <- max(1L, floor(sum(event) / 5L))
    
    selected_candidates <- character(0)
    current_df <- 0L
    
    for (nm in candidates) {
      
      candidate_data <- xdat[
        ,
        c(selected_candidates, nm),
        drop = FALSE
      ]
      
      candidate_mm <- stats::model.matrix(
        ~ .,
        data = candidate_data
      )
      
      candidate_df <- ncol(candidate_mm) - 1L
      
      if (candidate_df <= max_df) {
        selected_candidates <- c(selected_candidates, nm)
        current_df <- candidate_df
      }
    }
    
    candidates <- selected_candidates
    
    if (!length(candidates)) {
      stop(
        "No candidate variables satisfy the event-based ",
        "model degrees-of-freedom limit."
      )
    }
    
    dd <- xdat[, candidates, drop = FALSE]
    dd$.time <- time
    dd$.event <- event
    
    full_formula <- stats::as.formula(
      paste0(
        "survival::Surv(.time, .event) ~ ",
        paste(sprintf("`%s`", candidates), collapse = " + ")
      )
    )
    
    full_fit <- survival::coxph(
      full_formula,
      data = dd,
      ties = "efron",
      x = TRUE
    )
    
    null_fit <- survival::coxph(
      survival::Surv(.time, .event) ~ 1,
      data = dd,
      ties = "efron"
    )
    
    fit <- stats::step(
      null_fit,
      scope = list(
        lower = formula(null_fit),
        upper = formula(full_fit)
      ),
      direction = "both",
      trace = 0
    )
    
    selected <- attr(stats::terms(fit), "term.labels")
    
    selected <- gsub("`", "", selected, fixed = TRUE)
    
    list(
      selected = selected,
      result = fit,
      candidate_features = candidates,
      candidate_df = current_df,
      maximum_df = max_df
    )
  }
  
  # 8.9 Stability selection
  
  runners$stab_sel <- function() {
    
    if (!requireNamespace("glmnet", quietly = TRUE)) {
      stop("Package 'glmnet' is required.", call. = FALSE)
    }
    
    min_half_group <- floor(
      min(
        sum(event == 1L),
        sum(event == 0L)
      ) / 2
    )
    
    if (min_half_group < 3L) {
      stop(
        "`stab_sel` requires at least 6 events and 6 censored ",
        "observations to support 3-fold CV in half-sample subsampling."
      )
    }
    
    feature_counts <- stats::setNames(
      integer(length(usable)),
      usable
    )
    
    successful <- 0L
    errors <- character(0)
    
    i_event <- which(event == 1L)
    i_cens <- which(event == 0L)
    
    for (b in seq_len(as.integer(stability_reps))) {
      
      set.seed(derive_seed("stab_sel", b))
      
      ii <- c(
        sample(
          i_event,
          floor(length(i_event) / 2),
          replace = FALSE
        ),
        sample(
          i_cens,
          floor(length(i_cens) / 2),
          replace = FALSE
        )
      )
      
      ii <- sort(ii)
      
      fit <- tryCatch({
        
        min_sub <- min(
          sum(event[ii] == 1L),
          sum(event[ii] == 0L)
        )
        
        k_sub <- min(as.integer(nfolds), min_sub)
        
        if (k_sub < 3L) {
          stop(
            "Too few events/censored observations in subsample."
          )
        }
        
        foldid <- integer(length(ii))
        
        for (g in c(0L, 1L)) {
          
          jj <- which(event[ii] == g)
          
          foldid[jj] <- sample(
            rep(seq_len(k_sub), length.out = length(jj))
          )
        }
        
        glmnet::cv.glmnet(
          x = mm[ii, , drop = FALSE],
          y = survival::Surv(time[ii], event[ii]),
          family = "cox",
          alpha = 1,
          nfolds = k_sub,
          foldid = foldid,
          standardize = TRUE,
          type.measure = "deviance"
        )
        
      }, error = function(e) {
        
        errors <<- c(
          errors,
          paste0("Replicate ", b, ": ", conditionMessage(e))
        )
        
        NULL
      })
      
      if (is.null(fit)) {
        next
      }
      
      bmat <- as.matrix(
        stats::coef(
          fit,
          s = paste0("lambda.", glmnet_lambda)
        )
      )
      
      chosen_cols <- rownames(bmat)[
        is.finite(bmat[, 1L]) & abs(bmat[, 1L]) > 0
      ]
      
      chosen_cols <- intersect(chosen_cols, colnames(mm))
      
      chosen_features <- unique(mm_to_feature(chosen_cols))
      chosen_features <- intersect(chosen_features, usable)
      
      if (length(chosen_features)) {
        feature_counts[chosen_features] <-
          feature_counts[chosen_features] + 1L
      }
      
      successful <- successful + 1L
    }
    
    if (successful == 0L) {
      stop(
        "All stability-selection subsamples failed. ",
        paste(head(errors, 5L), collapse = " | ")
      )
    }
    
    feature_frequency <- feature_counts / successful
    
    selected <- names(feature_frequency)[
      feature_frequency >= stability_cutoff
    ]
    
    list(
      selected = selected,
      result = list(
        feature_selection_count = feature_counts,
        feature_frequency = feature_frequency,
        successful_replicates = successful,
        requested_replicates = as.integer(stability_reps),
        errors = errors
      ),
      feature_frequency = feature_frequency,
      successful_replicates = successful,
      failed_replicates = length(errors)
    )
  }
  
  # -----------------------------------------------------------------------
  # 9. Execute methods independently
  # -----------------------------------------------------------------------
  
  method_status <- data.frame(
    Method = methods,
    Status = rep("Pending", length(methods)),
    Selected_Count = rep(NA_integer_, length(methods)),
    Error = rep(NA_character_, length(methods)),
    stringsAsFactors = FALSE
  )
  
  selection_list <- list()
  method_results <- list()
  method_diagnostics <- list()
  
  compact_result <- function(x) {
    
    if (is.null(x)) {
      return(NULL)
    }
    
    if (is.data.frame(x)) {
      return(x)
    }
    
    if (is.list(x) &&
        !inherits(x, "glmnet") &&
        !inherits(x, "ranger") &&
        !inherits(x, "xgb.Booster") &&
        !inherits(x, "Boruta")) {
      return(x)
    }
    
    list(
      class = class(x),
      object_size_bytes = as.numeric(utils::object.size(x))
    )
  }
  
  for (m in methods) {
    
    if (verbose) {
      cat("Running ", m, " ... ", sep = "")
    }
    
    idx <- match(m, method_status$Method)
    
    if (m == "boruta" && !use_boruta) {
      
      method_status$Status[idx] <- "Skipped"
      method_status$Error[idx] <- "use_boruta = FALSE"
      
      if (verbose) {
        cat("SKIPPED\n")
      }
      
      next
    }
    
    set.seed(derive_seed(m))
    
    ans <- tryCatch(
      runners[[m]](),
      error = function(e) e
    )
    
    if (inherits(ans, "error")) {
      
      method_status$Status[idx] <- "Failed"
      method_status$Error[idx] <- conditionMessage(ans)
      
      if (verbose) {
        cat(
          "FAILED: ",
          conditionMessage(ans),
          "\n",
          sep = ""
        )
      }
      
      next
    }
    
    selected <- unique(as.character(ans$selected))
    
    selected <- selected[
      !is.na(selected) & nzchar(selected)
    ]
    
    selected <- intersect(selected, usable)
    
    selection_list[[m]] <- selected
    
    if (keep_results) {
      method_results[[m]] <- ans$result
    } else {
      method_results[[m]] <- compact_result(ans$result)
    }
    
    if (keep_diagnostics) {
      method_diagnostics[[m]] <- ans[
        setdiff(names(ans), c("selected", "result"))
      ]
    }
    
    method_status$Status[idx] <- "Success"
    method_status$Selected_Count[idx] <- length(selected)
    
    if (verbose) {
      cat("SUCCESS (", length(selected), " selected)\n", sep = "")
    }
  }
  
  # -----------------------------------------------------------------------
  # 10. Build method selection matrix
  # -----------------------------------------------------------------------
  
  method_table <- data.frame(
    Feature = all_features,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  successful_methods <- method_status$Method[
    method_status$Status == "Success"
  ]
  
  for (m in methods) {
    
    if (m %in% successful_methods) {
      
      selected_flag <- all_features %in% selection_list[[m]]
      
      # Features excluded during preprocessing were not evaluated.
      selected_flag[!all_features %in% usable] <- NA
      
      method_table[[m]] <- selected_flag
      
    } else {
      
      method_table[[m]] <- rep(NA, length(all_features))
    }
  }
  
  method_table$Preprocessing_Status <- ifelse(
    all_features %in% usable,
    "Included",
    "Excluded_constant_or_invalid"
  )
  
  # -----------------------------------------------------------------------
  # 11. Combine successful methods
  # -----------------------------------------------------------------------
  
  support_count <- stats::setNames(
    integer(length(all_features)),
    all_features
  )
  
  support_frequency <- stats::setNames(
    rep(NA_real_, length(all_features)),
    all_features
  )
  
  evaluated_count <- stats::setNames(
    integer(length(all_features)),
    all_features
  )
  
  if (!length(successful_methods)) {
    
    selected_final <- character(0)
    
    warning(
      "All requested methods failed or were skipped. See `method_status`.",
      call. = FALSE
    )
    
  } else {
    
    selection_matrix <- as.matrix(
      method_table[, successful_methods, drop = FALSE]
    )
    
    storage.mode(selection_matrix) <- "logical"
    
    evaluated_count <- rowSums(!is.na(selection_matrix))
    support_count <- rowSums(selection_matrix, na.rm = TRUE)
    
    names(support_count) <- all_features
    names(evaluated_count) <- all_features
    
    valid_frequency <- evaluated_count > 0L
    
    support_frequency[valid_frequency] <-
      support_count[valid_frequency] /
      evaluated_count[valid_frequency]
    
    if (combine == "union") {
      
      selected_final <- all_features[
        support_count >= 1L & valid_frequency
      ]
      
    } else if (combine == "intersection") {
      
      selected_final <- all_features[
        valid_frequency &
          support_count == evaluated_count
      ]
      
    } else {
      
      if (freq_cutoff > length(successful_methods)) {
        warning(
          "`freq_cutoff` exceeds the number of successful methods; ",
          "the final feature set may be empty.",
          call. = FALSE
        )
      }
      
      selected_final <- all_features[
        valid_frequency &
          support_count >= as.integer(freq_cutoff)
      ]
    }
  }
  
  # -----------------------------------------------------------------------
  # 12. Summary and return
  # -----------------------------------------------------------------------
  
  if (verbose) {
    
    cat(
      "\n[Feature Selection Summary]\n",
      "Successful: ",
      sum(method_status$Status == "Success"),
      "\n",
      "Failed: ",
      sum(method_status$Status == "Failed"),
      "\n",
      "Skipped: ",
      sum(method_status$Status == "Skipped"),
      "\n",
      "Selected: ",
      length(selected_final),
      " / ",
      length(all_features),
      "\n",
      sep = ""
    )
  }
  
  structure(
    list(
      selected = selected_final,
      method_table = method_table,
      method_results = method_results,
      method_status = method_status,
      selection_list = selection_list,
      method_diagnostics = method_diagnostics,
      support_count = support_count,
      support_frequency = support_frequency,
      evaluated_count = evaluated_count,
      successful_methods = successful_methods,
      candidate_features = all_features,
      preprocessing = list(
        eligible_features = usable,
        usable_features = usable,
        excluded_features = setdiff(all_features, usable),
        observed_fraction = observed_fraction,
        imputation = "None; complete predictor data required",
        model_matrix_columns = colnames(mm),
        expanded_feature_map = expanded_feature_map
      ),
      parameters = list(
        methods = methods,
        p_threshold = p_threshold,
        p_adjust_method = p_adjust_method,
        top_ratio = top_ratio,
        combine = combine,
        freq_cutoff = freq_cutoff,
        glmnet_lambda = glmnet_lambda,
        verbose = verbose,
        use_boruta = use_boruta,
        seed = seed,
        nfolds = nfolds,
        stability_reps = stability_reps,
        stability_cutoff = stability_cutoff,
        min_complete_fraction = min_complete_fraction,
        max_step_features = max_step_features,
        ntree = ntree,
        xgb_nrounds = xgb_nrounds,
        xgb_eta = xgb_eta,
        xgb_nthread = xgb_nthread,
        boruta_max_runs = boruta_max_runs,
        keep_results = keep_results,
        keep_diagnostics = keep_diagnostics
      ),
      combine = combine
    ),
    class = c("PrognosiXFeatureSelection", "list")
  )
}



#' Plot Multi-Method Feature Selection Consensus Heatmap
#'
#' Visualizes feature-selection results from multiple survival feature
#' selection methods. The heatmap distinguishes features included in the
#' final feature set, features selected by individual methods, features
#' not selected, and features that were not assessed.
#'
#' Selection support is calculated using successful methods and only
#' non-missing method assessments. Pairwise Jaccard dissimilarities used
#' for method clustering are calculated from features assessed by both
#' methods. Missing assessments are never treated as unselected.
#'
#' @param object A result list returned by
#'   \code{surv_feature_selection_multi()}, or a data frame containing
#'   feature names and method-specific selection indicators. For a
#'   data frame, the first recognized feature column is used; otherwise,
#'   the first column is treated as the feature column.
#' @param selected_features Optional character vector of features in the
#'   final selected set. If \code{NULL}, the function attempts to extract
#'   this information from \code{object$selected}.
#' @param max_features Maximum number of features displayed in the heatmap.
#'   Features in the final selected set are prioritized, followed by
#'   features with higher selection support.
#' @param title Plot title.
#' @param palette_name Name of any \pkg{RColorBrewer} palette (see
#'   \code{RColorBrewer::brewer.pal.info}). Colors are fixed by position
#'   in the palette: the 4th color is Included in Final Set, the 1st is
#'   Selected by Method, the 2nd is Not Selected, and the 9th is Not
#'   Assessed (positions are recycled for palettes with fewer colors).
#'   Defaults to \code{"Set3"}, i.e. #FB8072, #8DD3C7, #FFFFB3, #D9D9D9.
#' @param cluster_methods Logical. Whether to cluster methods using
#'   pairwise overlap-adjusted Jaccard dissimilarity.
#' @param save_plot Logical. Whether to save the plot as a PDF file.
#' @param save_dir Directory in which to save the plot.
#' @param file_name Output PDF file name.
#' @param width Plot width in inches.
#' @param height Plot height in inches. If \code{NULL}, height is
#'   determined from the number of displayed features.
#'
#' @return A list containing:
#' \describe{
#'   \item{plot}{The ggplot object.}
#'   \item{summary_table}{Feature-level selection support summary.}
#'   \item{method_columns}{Method columns in the input data.}
#'   \item{method_order}{Method order used in the plot.}
#'   \item{selected_features}{Final selected features retained in the input.}
#'   \item{plotted_features}{Features displayed in the heatmap.}
#'   \item{total_candidates}{Number of candidate features.}
#'   \item{color_mapping}{Named color mapping used in the plot.}
#'   \item{output_file}{Saved PDF path, or \code{NULL}.}
#' }
#'
#' @examples
#' \dontrun{
#' result <- surv_plot_selection_consensus(
#'   object = feature_selection_result,
#'   max_features = 40,
#'   palette_name = "Royal1"
#' )
#' print(result$plot)
#' }
#'
#' @importFrom rlang .data
#' @export
surv_plot_selection_consensus <- function(
    object,
    selected_features = NULL,
    max_features = 50L,
    title = "Multi-Method Feature Selection Consensus",
    palette_name = "Set3",
    cluster_methods = TRUE,
    save_plot = FALSE,
    save_dir = sub_dir("01_feature_selection"),
    file_name = "feature_selection_consensus_heatmap.pdf",
    width = 8,
    height = NULL
) {
  
  # ================================================================
  # 1. Validate arguments
  # ================================================================
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is required.",
      call. = FALSE
    )
  }
  
  if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
    stop(
      "Package 'RColorBrewer' is required for palette selection.",
      call. = FALSE
    )
  }
  
  if (!is.logical(cluster_methods) ||
      length(cluster_methods) != 1L ||
      is.na(cluster_methods)) {
    stop(
      "'cluster_methods' must be TRUE or FALSE.",
      call. = FALSE
    )
  }
  
  if (!is.logical(save_plot) ||
      length(save_plot) != 1L ||
      is.na(save_plot)) {
    stop(
      "'save_plot' must be TRUE or FALSE.",
      call. = FALSE
    )
  }
  
  if (!is.numeric(max_features) ||
      length(max_features) != 1L ||
      is.na(max_features) ||
      !is.finite(max_features) ||
      max_features < 1 ||
      max_features != floor(max_features)) {
    stop(
      "'max_features' must be a positive integer.",
      call. = FALSE
    )
  }
  
  max_features <- as.integer(max_features)
  
  if (!is.character(title) ||
      length(title) != 1L ||
      is.na(title) ||
      !nzchar(trimws(title))) {
    stop(
      "'title' must be a non-empty character string.",
      call. = FALSE
    )
  }
  
  if (!is.character(palette_name) ||
      length(palette_name) != 1L ||
      is.na(palette_name) ||
      !nzchar(trimws(palette_name))) {
    stop(
      "'palette_name' must be a non-empty character string.",
      call. = FALSE
    )
  }
  
  palette_name <- trimws(palette_name)
  
  if (!is.numeric(width) ||
      length(width) != 1L ||
      is.na(width) ||
      !is.finite(width) ||
      width <= 0) {
    stop(
      "'width' must be a positive finite number.",
      call. = FALSE
    )
  }
  
  if (!is.null(height)) {
    if (!is.numeric(height) ||
        length(height) != 1L ||
        is.na(height) ||
        !is.finite(height) ||
        height <= 0) {
      stop(
        "'height' must be NULL or a positive finite number.",
        call. = FALSE
      )
    }
  }
  
  if (!is.character(save_dir) ||
      length(save_dir) != 1L ||
      is.na(save_dir) ||
      !nzchar(trimws(save_dir))) {
    stop(
      "'save_dir' must be a non-empty character string.",
      call. = FALSE
    )
  }
  
  if (!is.character(file_name) ||
      length(file_name) != 1L ||
      is.na(file_name) ||
      !nzchar(trimws(file_name))) {
    stop(
      "'file_name' must be a non-empty character string.",
      call. = FALSE
    )
  }
  
  if (grepl("[/\\\\]", file_name)) {
    stop(
      "'file_name' must be a file name, not a path.",
      call. = FALSE
    )
  }
  
  if (!grepl("\\.pdf$", file_name, ignore.case = TRUE)) {
    stop(
      "'file_name' must have a .pdf extension.",
      call. = FALSE
    )
  }
  
  # ================================================================
  # 2. Extract method table and selected features
  # ================================================================
  
  method_status <- NULL
  
  if (is.list(object) && !is.data.frame(object)) {
    
    if (is.null(object$method_table)) {
      stop(
        "The input list must contain a 'method_table' element.",
        call. = FALSE
      )
    }
    
    method_table <- object$method_table
    method_status <- object$method_status
    
    if (is.null(selected_features)) {
      selected_features <- object$selected
    }
    
  } else if (is.data.frame(object)) {
    
    method_table <- object
    
  } else {
    
    stop(
      "'object' must be a result list or a data frame.",
      call. = FALSE
    )
  }
  
  if (!is.data.frame(method_table)) {
    stop(
      "'method_table' must be a data frame.",
      call. = FALSE
    )
  }
  
  if (nrow(method_table) < 1L) {
    stop(
      "'method_table' contains no candidate features.",
      call. = FALSE
    )
  }
  
  if (ncol(method_table) < 2L) {
    stop(
      "'method_table' must contain a feature column and at least one method column.",
      call. = FALSE
    )
  }
  
  if (is.null(names(method_table)) ||
      anyNA(names(method_table)) ||
      any(!nzchar(names(method_table)))) {
    stop(
      "'method_table' must have non-missing, non-empty column names.",
      call. = FALSE
    )
  }
  
  if (anyDuplicated(names(method_table))) {
    stop(
      "'method_table' must have unique column names.",
      call. = FALSE
    )
  }
  
  # Identify feature column.
  feature_candidates <- c(
    "Feature",
    "feature",
    "FEATURE",
    "Gene",
    "gene",
    "ID",
    "id"
  )
  
  matched_feature_col <- intersect(
    feature_candidates,
    names(method_table)
  )
  
  if (length(matched_feature_col) > 0L) {
    
    feature_col <- matched_feature_col[1L]
    
  } else {
    
    feature_col <- names(method_table)[1L]
    
    warning(
      "No recognized feature column name was found. ",
      "The first column ('",
      feature_col,
      "') is being treated as the feature column.",
      call. = FALSE
    )
  }
  
  feature_names <- trimws(
    as.character(method_table[[feature_col]])
  )
  
  if (anyNA(feature_names) ||
      any(!nzchar(feature_names))) {
    stop(
      "Feature names must not be missing or empty.",
      call. = FALSE
    )
  }
  
  if (anyDuplicated(feature_names)) {
    stop(
      "Feature names must be unique in 'method_table'.",
      call. = FALSE
    )
  }
  
  # Preprocessing_Status is bookkeeping written by
  # surv_feature_selection_multi(), not a selection method.
  method_columns <- setdiff(
    names(method_table),
    c(feature_col, "Preprocessing_Status")
  )
  
  if (length(method_columns) < 1L) {
    stop(
      "No method-specific selection columns were found.",
      call. = FALSE
    )
  }
  
  # ================================================================
  # 3. Parse selection indicators
  # ================================================================
  
  parse_selection_flag <- function(x, column_name) {
    
    if (is.logical(x)) {
      return(x)
    }
    
    if (is.numeric(x) || is.integer(x)) {
      
      observed <- unique(
        x[!is.na(x)]
      )
      
      if (length(observed) > 0L &&
          !all(is.finite(observed))) {
        stop(
          "Method column '",
          column_name,
          "' contains non-finite numeric values.",
          call. = FALSE
        )
      }
      
      if (length(observed) > 0L &&
          !all(observed %in% c(0, 1))) {
        stop(
          "Numeric method column '",
          column_name,
          "' must contain only 0, 1, or NA.",
          call. = FALSE
        )
      }
      
      out <- rep(
        NA,
        length(x)
      )
      
      valid <- !is.na(x)
      
      out[valid] <- x[valid] == 1
      
      return(out)
    }
    
    if (is.factor(x)) {
      x <- as.character(x)
    }
    
    if (is.character(x)) {
      
      x <- tolower(trimws(x))
      
      x[x == ""] <- NA_character_
      
      true_values <- c(
        "true",
        "t",
        "yes",
        "y",
        "1",
        "selected",
        "select",
        "*"
      )
      
      false_values <- c(
        "false",
        "f",
        "no",
        "n",
        "0",
        "not selected",
        "not_selected",
        "unselected"
      )
      
      observed <- unique(
        x[!is.na(x)]
      )
      
      unknown <- setdiff(
        observed,
        c(true_values, false_values)
      )
      
      if (length(unknown) > 0L) {
        stop(
          "Unrecognized values in method column '",
          column_name,
          "': ",
          paste(unknown, collapse = ", "),
          ". Use logical values, 0/1, or recognized selection labels.",
          call. = FALSE
        )
      }
      
      out <- rep(
        NA,
        length(x)
      )
      
      out[!is.na(x) & x %in% true_values] <- TRUE
      out[!is.na(x) & x %in% false_values] <- FALSE
      
      return(out)
    }
    
    stop(
      "Unsupported data type in method column '",
      column_name,
      "'. Use logical, numeric 0/1, or character indicators.",
      call. = FALSE
    )
  }
  
  selection_data <- lapply(
    method_columns,
    function(m) {
      parse_selection_flag(
        method_table[[m]],
        column_name = m
      )
    }
  )
  
  names(selection_data) <- method_columns
  
  selection_matrix <- do.call(
    cbind,
    selection_data
  )
  
  if (is.null(dim(selection_matrix))) {
    selection_matrix <- matrix(
      selection_matrix,
      ncol = 1L,
      dimnames = list(
        NULL,
        method_columns
      )
    )
  }
  
  storage.mode(selection_matrix) <- "logical"
  
  rownames(selection_matrix) <- feature_names
  colnames(selection_matrix) <- method_columns
  
  # ================================================================
  # 4. Apply method status
  # ================================================================
  
  if (!is.null(method_status)) {
    
    if (!is.data.frame(method_status)) {
      stop(
        "'method_status' must be a data frame.",
        call. = FALSE
      )
    }
    
    required_status_cols <- c(
      "Method",
      "Status"
    )
    
    missing_status_cols <- setdiff(
      required_status_cols,
      names(method_status)
    )
    
    if (length(missing_status_cols) > 0L) {
      stop(
        "'method_status' must contain columns: Method and Status.",
        call. = FALSE
      )
    }
    
    status_methods <- trimws(
      as.character(method_status$Method)
    )
    
    status_values <- tolower(
      trimws(as.character(method_status$Status))
    )
    
    if (anyNA(status_methods) ||
        any(!nzchar(status_methods))) {
      stop(
        "'method_status$Method' contains missing or empty method names.",
        call. = FALSE
      )
    }
    
    if (anyDuplicated(status_methods)) {
      stop(
        "'method_status$Method' contains duplicated method names after trimming.",
        call. = FALSE
      )
    }
    
    if (anyNA(status_values) ||
        any(!nzchar(status_values))) {
      warning(
        "Missing or empty method status values were treated as unsuccessful.",
        call. = FALSE
      )
    }
    
    known_statuses <- c(
      "success",
      "failed",
      "failure",
      "error",
      "skipped",
      "not run",
      "not_run",
      "pending",
      "unavailable",
      "not available",
      "not_available",
      "cancelled",
      "canceled"
    )
    
    unknown_statuses <- setdiff(
      unique(status_values[!is.na(status_values)]),
      known_statuses
    )
    
    if (length(unknown_statuses) > 0L) {
      warning(
        "Unrecognized method status values were treated as unsuccessful: ",
        paste(unknown_statuses, collapse = ", "),
        call. = FALSE
      )
    }
    
    for (m in method_columns) {
      
      idx <- match(
        m,
        status_methods
      )
      
      if (is.na(idx)) {
        
        selection_matrix[, m] <- NA
        
        warning(
          "No status entry was found for method '",
          m,
          "'. Its selections were treated as not assessed.",
          call. = FALSE
        )
        
      } else if (is.na(status_values[idx]) ||
                 status_values[idx] != "success") {
        
        selection_matrix[, m] <- NA
      }
    }
  }
  
  # ================================================================
  # 5. Validate final selected features
  # ================================================================
  
  if (is.null(selected_features)) {
    
    selected_features <- character(0)
    
  } else {
    
    if (is.factor(selected_features)) {
      selected_features <- as.character(selected_features)
    }
    
    if (!is.character(selected_features)) {
      stop(
        "'selected_features' must be a character vector or NULL.",
        call. = FALSE
      )
    }
    
    selected_features <- unique(
      trimws(selected_features)
    )
    
    selected_features <- selected_features[
      !is.na(selected_features) &
        nzchar(selected_features)
    ]
  }
  
  unmatched_selected <- setdiff(
    selected_features,
    feature_names
  )
  
  if (length(unmatched_selected) > 0L) {
    warning(
      "The following selected features were not found in method_table ",
      "and were excluded: ",
      paste(unmatched_selected, collapse = ", "),
      call. = FALSE
    )
  }
  
  selected_features <- intersect(
    selected_features,
    feature_names
  )
  
  # ================================================================
  # 6. Calculate feature-level selection support
  # ================================================================
  
  assessed_matrix <- !is.na(selection_matrix)
  
  selected_matrix <- (
    !is.na(selection_matrix) &
      selection_matrix
  )
  
  support_count <- rowSums(
    selected_matrix
  )
  
  methods_assessed <- rowSums(
    assessed_matrix
  )
  
  support_rate <- rep(
    NA_real_,
    length(feature_names)
  )
  
  valid_rate <- methods_assessed > 0L
  
  support_rate[valid_rate] <-
    support_count[valid_rate] /
    methods_assessed[valid_rate]
  
  selected_by_methods <- vapply(
    seq_along(feature_names),
    function(i) {
      
      chosen <- colnames(selection_matrix)[
        selected_matrix[i, ]
      ]
      
      if (length(chosen) == 0L) {
        return("")
      }
      
      paste(
        chosen,
        collapse = "; "
      )
    },
    character(1)
  )
  
  summary_table <- data.frame(
    Feature = feature_names,
    In_Final_Set = feature_names %in% selected_features,
    Support_Count = as.integer(support_count),
    Methods_Assessed = as.integer(methods_assessed),
    Support_Rate = support_rate,
    Selection_Methods = selected_by_methods,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  # ================================================================
  # 7. Rank features for visualization
  # ================================================================
  
  ranking_order <- order(
    !summary_table$In_Final_Set,
    -ifelse(
      is.na(summary_table$Support_Rate),
      -Inf,
      summary_table$Support_Rate
    ),
    -summary_table$Support_Count,
    summary_table$Feature,
    method = "radix"
  )
  
  summary_table <- summary_table[
    ranking_order,
    ,
    drop = FALSE
  ]
  
  n_plot <- min(
    max_features,
    nrow(summary_table)
  )
  
  plotted_features <- summary_table$Feature[
    seq_len(n_plot)
  ]
  
  # ================================================================
  # 8. Cluster methods using pairwise complete Jaccard distance
  # ================================================================
  
  order_methods_by_pattern <- function(mat) {
    
    method_names <- colnames(mat)
    
    if (ncol(mat) <= 1L) {
      return(method_names)
    }
    
    observed_methods <- method_names[
      colSums(!is.na(mat)) > 0L
    ]
    
    unassessed_methods <- setdiff(
      method_names,
      observed_methods
    )
    
    if (length(observed_methods) <= 1L) {
      return(
        c(
          observed_methods,
          unassessed_methods
        )
      )
    }
    
    observed_mat <- mat[
      ,
      observed_methods,
      drop = FALSE
    ]
    
    n_methods <- length(observed_methods)
    
    distance_matrix <- matrix(
      0,
      nrow = n_methods,
      ncol = n_methods,
      dimnames = list(
        observed_methods,
        observed_methods
      )
    )
    
    for (i in seq_len(n_methods - 1L)) {
      
      for (j in seq.int(i + 1L, n_methods)) {
        
        x <- observed_mat[, i]
        y <- observed_mat[, j]
        
        jointly_assessed <- (
          !is.na(x) &
            !is.na(y)
        )
        
        if (!any(jointly_assessed)) {
          
          # No common assessed features.
          d <- 1
          
        } else {
          
          x_common <- x[jointly_assessed]
          y_common <- y[jointly_assessed]
          
          union_count <- sum(
            x_common | y_common
          )
          
          intersection_count <- sum(
            x_common & y_common
          )
          
          # Both methods selected no features in the common
          # assessment set: define their dissimilarity as zero.
          if (union_count == 0L) {
            d <- 0
          } else {
            d <- 1 -
              intersection_count / union_count
          }
        }
        
        distance_matrix[i, j] <- d
        distance_matrix[j, i] <- d
      }
    }
    
    clustered_order <- tryCatch(
      {
        hc <- stats::hclust(
          stats::as.dist(distance_matrix),
          method = "average"
        )
        
        observed_methods[hc$order]
      },
      error = function(e) {
        
        warning(
          "Method clustering failed; original method order was retained. ",
          conditionMessage(e),
          call. = FALSE
        )
        
        observed_methods
      }
    )
    
    c(
      clustered_order,
      unassessed_methods
    )
  }
  
  method_order <- if (cluster_methods) {
    
    order_methods_by_pattern(
      selection_matrix
    )
    
  } else {
    
    method_columns
  }
  
  # ================================================================
  # 9. Construct plotting data
  # ================================================================
  
  plot_matrix <- selection_matrix[
    plotted_features,
    method_order,
    drop = FALSE
  ]
  
  plot_data <- expand.grid(
    Feature = plotted_features,
    Method = method_order,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  
  # expand.grid varies Feature fastest; as.vector(matrix) follows
  # column-major order, so these two structures are aligned.
  plot_data$Selection <- as.vector(
    plot_matrix
  )
  
  in_final_set <- (
    plot_data$Feature %in% selected_features
  )
  
  state <- rep(
    "Not Assessed",
    nrow(plot_data)
  )
  
  assessed <- !is.na(plot_data$Selection)
  
  state[
    assessed & !plot_data$Selection
  ] <- "Not Selected"
  
  state[
    assessed & plot_data$Selection
  ] <- "Selected by Method"
  
  state[
    assessed &
      plot_data$Selection &
      in_final_set
  ] <- "Included in Final Set"
  
  state_levels <- c(
    "Included in Final Set",
    "Selected by Method",
    "Not Selected",
    "Not Assessed"
  )
  
  plot_data$State <- factor(
    state,
    levels = state_levels
  )
  
  plot_data$StateLabel <- ifelse(
    is.na(plot_data$Selection),
    "NA",
    ifelse(
      plot_data$Selection,
      "Yes",
      "No"
    )
  )
  
  plot_data$Feature <- factor(
    plot_data$Feature,
    levels = rev(plotted_features)
  )
  
  plot_data$Method <- factor(
    plot_data$Method,
    levels = method_order
  )
  
  # ================================================================
  # 10. Generate ColorBrewer color palette
  # ================================================================
  
  if (!palette_name %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop(
      "Unknown palette_name: '",
      palette_name,
      "'. See RColorBrewer::brewer.pal.info for available palettes.",
      call. = FALSE
    )
  }
  
  brewer_cols <- RColorBrewer::brewer.pal(
    RColorBrewer::brewer.pal.info[palette_name, "maxcolors"],
    palette_name
  )
  
  # Fixed positions: Included in Final Set, Selected by Method,
  # Not Selected, Not Assessed (recycled for short palettes).
  palette_colors <- brewer_cols[
    (c(4L, 1L, 2L, 9L) - 1L) %% length(brewer_cols) + 1L
  ]
  
  color_mapping <- stats::setNames(
    palette_colors,
    state_levels
  )
  
  # ================================================================
  # 11. Construct heatmap
  # ================================================================
  
  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(
      x = .data$Method,
      y = .data$Feature,
      fill = .data$State
    )
  ) +
    ggplot2::geom_tile(
      color = "white",
      linewidth = 0.35
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = .data$StateLabel
      ),
      size = 2.7,
      color = "#333333"
    ) +
    ggplot2::scale_fill_manual(
      values = color_mapping,
      breaks = state_levels,
      drop = FALSE,
      name = "Selection status"
    ) +
    ggplot2::labs(
      title = title,
      x = "Feature selection method",
      y = "Candidate feature"
    ) +
    ggplot2::theme_minimal(
      base_size = 11
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 13,
        hjust = 0.5
      ),
      axis.title = ggplot2::element_text(
        face = "bold"
      ),
      axis.text.x = ggplot2::element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.text.y = ggplot2::element_text(
        size = 8
      ),
      panel.grid = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(
        face = "bold"
      ),
      legend.position = "right",
      plot.margin = ggplot2::margin(
        t = 10,
        r = 10,
        b = 10,
        l = 10
      )
    )
  
  # ================================================================
  # 12. Save plot
  # ================================================================
  
  output_file <- NULL
  
  if (save_plot) {
    
    if (!dir.exists(save_dir)) {
      
      dir.create(
        save_dir,
        recursive = TRUE,
        showWarnings = FALSE
      )
    }
    
    if (!dir.exists(save_dir)) {
      stop(
        "Could not create output directory: ",
        save_dir,
        call. = FALSE
      )
    }
    
    output_file <- file.path(
      save_dir,
      file_name
    )
    
    if (is.null(height)) {
      
      plot_height <- max(
        5,
        min(
          20,
          2.5 + 0.22 * length(plotted_features)
        )
      )
      
    } else {
      
      plot_height <- height
    }
    
    ggplot2::ggsave(
      filename = output_file,
      plot = p,
      device = "pdf",
      width = width,
      height = plot_height,
      units = "in",
      limitsize = TRUE
    )
  }
  
  # ================================================================
  # 13. Return results
  # ================================================================
  
  result <- list(
    plot = p,
    summary_table = summary_table,
    method_columns = method_columns,
    method_order = method_order,
    selected_features = selected_features,
    plotted_features = plotted_features,
    total_candidates = length(feature_names),
    color_mapping = color_mapping,
    output_file = output_file
  )
  
  class(result) <- c(
    "surv_selection_consensus_plot",
    "list"
  )
  
  return(result)
}


#' Decision Curve Analysis for One or More Survival Models
#'
#' Computes and plots decision curves at a specified time point for one or more
#' survival models using standard Kaplan-Meier corrections via the 'dcurves' package.
#' Supports highly flexible aesthetic configurations for colors and linetypes.
#'
#' @param learners A **named list** of trained `mlr3` survival learners.
#'   Each element must be a learner that supports `"distr"` predictions.
#'   Example: `list("Ranger" = learner_ranger)`.
#' @param object A `TaskSurv` or `PrognosiX` object containing the validation data.
#' @param eval_time Numeric. The time point at which to evaluate event probabilities.
#' @param thresholds Numeric vector. Risk thresholds (probabilities of event) at
#'   which net benefit is calculated. Defaults to `seq(0.01, 0.99, length.out = 50)`.
#' @param colors Character vector or single string. Can be:
#'   - A built-in palette keyword: `"default"`, `"clinical"`, `"vibrant"`, or `"jama"`.
#'   - A fully/partially named vector, e.g. `c(Ranger = "#2c7fb8")`. Missing reference
#'     strategies (`TreatAll`, `TreatNone`) will be filled automatically with high-contrast distinct colors.
#' @param linetypes Named character vector of line types for the strategies.
#'   Can be partially named (e.g., `c(Ranger = "solid")`); missing reference styles
#'   will default to distinct `"dashed"` and `"dotted"` profiles automatically.
#' @param include_reference Logical. Should the "Treat All" and "Treat None" curves be added? Default is `TRUE`.
#' @param ylim Numeric vector of length 2. Y-axis limits for net benefit. Defaults to `c(-0.05, NA)`.
#' @param title Character. Custom plot title.
#' @param subtitle Character. Custom plot subtitle.
#' @param print_stats Logical. Should summary statistics be printed to the console? Default `TRUE`.
#' @param clin_range Numeric vector of length 2. Default is `c(0.05, 0.5)`.
#'
#' @return A list with three components: `plot`, `table`, and `summary`.
#'
#' @importFrom survival Surv
#' @importFrom tibble as_tibble
#' @importFrom ggplot2 ggplot aes geom_line labs scale_color_manual scale_linetype_manual coord_cartesian theme_minimal
#' @importFrom tidyr pivot_wider
#' @export
#' @examples
#' \dontrun{
#' veteran <- survival::veteran
#' task <- surv_create_surv_task(veteran, time_col = "time", event_col = "status")
#' lrn <- surv_get_learner("surv.coxph", task)
#' lrn$train(task)
#' lrn$predict_type <- "distr"
#'
#' dca_res <- plot_dca_survival(
#'   learners = list("Cox" = lrn), object = task,
#'   eval_time = 90, clin_range = c(0.05, 0.5), print_stats = FALSE
#' )
#' }
plot_dca_survival <- function(learners,
                                object,
                                eval_time,
                                thresholds = seq(0.01, 0.99, length.out = 50),
                                colors = NULL,
                                linetypes = NULL,
                                include_reference = TRUE,
                                ylim = c(-0.05, NA),
                                title = NULL,
                                subtitle = NULL,
                                print_stats = TRUE,
                                clin_range = c(0.05, 0.5)) {
  .require_pkgs("dcurves")
    
    # ---- 1. Input validation and Task extraction  ------------------------------
    if (!is.list(learners) || is.null(names(learners))) {
      stop("'learners' must be a named list (e.g., list(Model1 = lrn1, Model2 = lrn2))")
    }
    if (length(learners) == 0) stop("At least one learner is required.")
    if (!is.numeric(eval_time) || length(eval_time) != 1) stop("'eval_time' must be a single number.")
    if (!is.numeric(clin_range) || length(clin_range) != 2 || clin_range[1] >= clin_range[2]) {
      stop("'clin_range' must be a numeric vector of length 2 with min < max.")
    }
    
    if (inherits(object, "TaskSurv")) {
      task <- object
    } else if (inherits(object, "PrognosiX")) {
      task <- surv_extract_task(object)
    } else {
      stop("object must be a TaskSurv or PrognosiX object.")
    }
    
    data_df <- as.data.frame(task$data())
    time_var <- task$target_names[1]
    status_var <- task$target_names[2]
    
    # ---- 2. Safely extract predicted event probability from mlr3 learners [1 - S(t)] ---------
    dca_data <- data_df[, c(time_var, status_var), drop = FALSE]
    
    for (nm in names(learners)) {
      lrn <- learners[[nm]]
      if (!"distr" %in% lrn$predict_types) {
        stop(sprintf("Learner '%s' does not support 'distr' predictions.", lrn$id))
      }
      lrn$predict_type <- "distr"
      pred <- lrn$predict(task)
      
      surv_prob <- as.numeric(pred$distr$survival(eval_time))
      dca_data[[nm]] <- 1 - surv_prob
    }
    
    # ---- 3. Standard survival DCA calculation using dcurves -----------------------
    formula_str <- sprintf("survival::Surv(%s, %s) ~ %s", 
                           time_var, status_var, 
                           paste(names(learners), collapse = " + "))
    
    dca_obj <- dcurves::dca(
      formula = as.formula(formula_str),
      data = dca_data,
      time = eval_time,
      thresholds = thresholds
    )
    
    nb_table <- as.data.frame(tibble::as_tibble(dca_obj))
    
    colnames(nb_table)[colnames(nb_table) == "variable"]    <- "Strategy"
    colnames(nb_table)[colnames(nb_table) == "threshold"]   <- "Threshold"
    colnames(nb_table)[colnames(nb_table) == "net_benefit"] <- "NetBenefit"
    
    if (!include_reference) {
      nb_table <- nb_table[!nb_table$Strategy %in% c("all", "none"), ]
    } else {
      nb_table$Strategy <- ifelse(nb_table$Strategy == "all", "TreatAll",
                                  ifelse(nb_table$Strategy == "none", "TreatNone", nb_table$Strategy))
    }
    
    all_strategies <- unique(nb_table$Strategy)
    model_names <- names(learners)
    
    # ---- 4. Automated aesthetic settings (high-contrast colors and line types) ----------------------------
    default_ref_colors <- c("TreatAll" = "#E69F00", "TreatNone" = "#000000") 
    default_ref_lts    <- c("TreatAll" = "dashed", "TreatNone" = "dotted")
    
    if (is.null(colors)) {
      hues <- seq(15, 375, length.out = length(model_names) + 1)
      mod_cols <- grDevices::hcl(hues[1:length(model_names)], l = 55, c = 90)
      names(mod_cols) <- model_names
      colors <- c(mod_cols, default_ref_colors)
    } else if (is.character(colors) && length(colors) == 1) {
      pal_choice <- tolower(colors)
      if (pal_choice == "clinical") {
        mod_cols <- c("#00A087FF", "#3C5488FF", "#4DBBD5FF")[1:length(model_names)]
        names(mod_cols) <- model_names
        colors <- c(mod_cols, "TreatAll" = "#E64B35FF", "TreatNone" = "#111111")
      } else if (pal_choice == "vibrant") {
        mod_cols <- c("#0073C2FF", "#CD534CFF", "#7AA6C2FF")[1:length(model_names)]
        names(mod_cols) <- model_names
        colors <- c(mod_cols, "TreatAll" = "#EFC000FF", "TreatNone" = "#000000")
      } else if (pal_choice == "jama") {
        mod_cols <- c("#374E55FF", "#DF8F44FF", "#00A1D5FF")[1:length(model_names)]
        names(mod_cols) <- model_names
        colors <- c(mod_cols, "TreatAll" = "#B24745FF", "TreatNone" = "#79AF97FF")
      } else {
        hues <- seq(15, 375, length.out = length(model_names) + 1)
        mod_cols <- grDevices::hcl(hues[1:length(model_names)], l = 55, c = 90)
        names(mod_cols) <- model_names
        colors <- c(mod_cols, default_ref_colors)
      }
    } else {
      missing_refs <- setdiff(c("TreatAll", "TreatNone"), names(colors))
      if (length(missing_refs) > 0) {
        colors <- c(colors, default_ref_colors[missing_refs])
      }
    }
    
    if (is.null(linetypes)) {
      lt <- rep("solid", length(all_strategies))
      names(lt) <- all_strategies
      if ("TreatAll" %in% all_strategies) lt["TreatAll"] <- "dashed"
      if ("TreatNone" %in% all_strategies) lt["TreatNone"] <- "dotted"
      linetypes <- lt
    } else {
      missing_lts <- setdiff(c("TreatAll", "TreatNone"), names(linetypes))
      if (length(missing_lts) > 0) {
        linetypes <- c(linetypes, default_ref_lts[missing_lts])
      }
      unmapped_models <- setdiff(model_names, names(linetypes))
      if (length(unmapped_models) > 0) {
        extra_lts <- rep("solid", length(unmapped_models))
        names(extra_lts) <- unmapped_models
        linetypes <- c(linetypes, extra_lts)
      }
    }
    
    # ---- 5. Build ggplot (using coord_cartesian to avoid data clipping warnings) -----------------
    if (is.null(title)) title <- "Decision Curve Analysis"
    if (is.null(subtitle)) subtitle <- paste("Time =", eval_time, "| Validation set")
    
    p <- ggplot2::ggplot(nb_table, ggplot2::aes(x = Threshold, y = NetBenefit, 
                                                color = Strategy, linetype = Strategy)) +
      ggplot2::geom_line(linewidth = 1.1) +
      ggplot2::scale_color_manual(values = colors) +
      ggplot2::scale_linetype_manual(values = linetypes) +
      ggplot2::labs(title = title, subtitle = subtitle,
                    x = "Risk Threshold (Probability of Event)",
                    y = "Net Benefit",
                    color = "Strategy", linetype = "Strategy") +
      ggplot2::coord_cartesian(ylim = ylim) # Core fix: avoid warnings and preserve full curve continuity
    
    if (requireNamespace("ggprism", quietly = TRUE)) {
      p <- p + ggprism::theme_prism()
    } else {
      p <- p + ggplot2::theme_minimal()
    }
    
    # ---- 6. Metric evaluation within clinically relevant range (smartly adapts to user-defined risk threshold) ---------------------
    max_avail_thr <- max(nb_table$Threshold, na.rm = TRUE)
    if (clin_range[2] > max_avail_thr) {
      clin_range[2] <- max_avail_thr # Auto-align evaluation upper bound to user input max threshold, prevent out-of-bounds
    }
    
    summary_stats <- data.frame()
    
    for (nm in model_names) {
      model_nb <- nb_table[nb_table$Strategy == nm, ]
      idx <- which(model_nb$Threshold >= clin_range[1] & model_nb$Threshold <= clin_range[2])
      if (length(idx) == 0) idx <- seq_len(nrow(model_nb))
      
      nb_clin <- model_nb$NetBenefit[idx]
      thr_clin <- model_nb$Threshold[idx]
      
      max_nb   <- max(nb_clin, na.rm = TRUE)
      best_thr <- thr_clin[which.max(nb_clin)]
      avg_nb   <- mean(nb_clin, na.rm = TRUE)
      
      treat_all_clin <- nb_table[nb_table$Strategy == "TreatAll" & nb_table$Threshold %in% thr_clin, "NetBenefit"]
      avg_gain <- if(length(treat_all_clin) == length(nb_clin)) mean(nb_clin - treat_all_clin, na.rm = TRUE) else NA
      
      summary_stats <- rbind(summary_stats, data.frame(
        Model = nm,
        ClinRange_Min = clin_range[1],
        ClinRange_Max = clin_range[2],
        Max_NetBenefit = round(max_nb, 4),
        Threshold_at_Max = round(best_thr, 4),
        Avg_NetBenefit = round(avg_nb, 4),
        Avg_NetBenefit_Gain = round(avg_gain, 4)  # Removed invalid and non-standard AUC_NetBenefit metric
      ))
    }
    
    if (print_stats) {
      cat("\n========== DCA Summary (Clinical Range: [", clin_range[1], ", ", clin_range[2], "]) ==========\n", sep = "")
      cat("  Calculated using standard Kaplan-Meier survival adjustments via 'dcurves'.\n")
      print(summary_stats, row.names = FALSE)
      cat("========================================================================\n")
    }
    
    # ---- 7. Matrix form output (Core fix: remove unique attribute columns, ensure wide table perfect alignment) -------
    nb_table_core <- nb_table[, c("Threshold", "Strategy", "NetBenefit")]
    dca_wide <- tidyr::pivot_wider(nb_table_core, names_from = Strategy, values_from = NetBenefit)
    
    invisible(list(
      plot = p,
      table = as.data.frame(dca_wide),
      summary = summary_stats
    ))
  }
                           
#' List all available feature selection methods in surv_feature_selection_multi
#'
#' @param verbose If TRUE, prints the table to console. If FALSE, returns the data frame.
#' @return A data frame with columns: Method, Description, RequiredPackages, Recommendation.
#' @export
#'
#' @examples
#' \dontrun{
#' list_surv_feature_methods()
#' }
list_surv_feature_methods <- function(verbose = TRUE) {
  .require_pkgs(c("randomForestSRC", "c060"))
  methods_df <- data.frame(
    Method = c(
      "uni_cox", "lasso", "ridge", "enet", "rf_imp", "rfsrc_imp",
      "xgb_imp", "vimp", "boruta", "stepwise", "stab_sel"
    ),
    Description = c(
      "Univariate Cox regression (p < threshold)",
      "LASSO penalized Cox (lambda.min)",
      "Ridge penalized Cox",
      "Elastic net (alpha = 0.5, cross-validated)",
      "Random forest (ranger) permutation importance, keep top ratio",
      "Random survival forest (randomForestSRC) importance, keep top ratio",
      "XGBoost gain importance, keep top ratio",
      "VIMP variable importance from randomForestSRC (robust, recommended)",
      "Boruta wrapper algorithm (default OFF, may fail on survival data)",
      "Stepwise Cox regression (both directions, AIC) - low-dimensional only",
      "Stability selection with Lasso via c060::stabpath"
    ),
    RequiredPackages = c(
      "survival (built-in)",
      "glmnet (via mlr3learners)",
      "glmnet",
      "glmnet",
      "ranger (mlr3learners)",
      "randomForestSRC",
      "xgboost (mlr3extralearners)",
      "randomForestSRC",
      "Boruta, randomForest (optional)",
      "MASS",
      "c060"
    ),
    Recommendation = c(
      "* * * * * (must-have)",
      "* * * * * (top choice)",
      "* * * * * (high collinearity)",
      "* * * * * (often best glmnet)",
      "* * * * * (nonlinear effects)",
      "* * * * * (survival-specialized)",
      "* * * * * (handles missing data)",
      "* * * * * (stable, official RF method)",
      "* * * * * (use with caution, OFF by default)",
      "* * * * * (only for low dimension, p < 30)",
      "* * * * * (robust for high-dim)"
    ),
    stringsAsFactors = FALSE
  )
  
  if (verbose) {
    cat("\n============================================================\n")
    cat("Survival Feature Selection Methods (updated)\n")
    cat("============================================================\n\n")
    print(methods_df, row.names = FALSE)
    cat("\n[Note] Use combine = 'union', 'intersection', or 'freq'.\n")
    cat("Recommended production set: c('uni_cox', 'lasso', 'vimp', 'rf_imp')\n")
  }
  
  invisible(methods_df)
}

# Short alias
print_surv_feature_methods <- function() {
  list_surv_feature_methods(verbose = TRUE)
}

# =========================================================================
# Internal Helpers
# =========================================================================
#' Convert SurvSHAP Result to Long Format
#'
#' Internal helper function to convert the output from \code{survex} SHAP
#' calculations into a tidy long-format data frame.
#'
#' @param shap_obj The SHAP object returned by \code{survex}.
#' @param obs_idx The indices of observations explained.
#' @param features The original feature data frame.
#'
#' @return A data frame with columns: \code{time}, \code{feature}, \code{shap_value},
#'   and \code{observation}.
#'
#' @keywords internal
#' @noRd
.survshap_to_long <- function(shap_obj, obs_idx, features) {
  result <- shap_obj$result
  times  <- shap_obj$eval_times
  var_vals <- features[obs_idx, , drop = FALSE]
  obs_names <- rownames(var_vals)
  if (is.null(obs_names)) obs_names <- as.character(obs_idx)
  
  if (is.data.frame(result)) {
    df_long <- .df_to_long(result, times, obs_names[1L])
    return(df_long)
  }
  
  if (is.list(result)) {
    n <- length(result)
    long_list <- lapply(seq_len(n), function(i) {
      .df_to_long(as.data.frame(result[[i]]), times, obs_names[i])
    })
    return(do.call(rbind, long_list))
  }
  
  stop("Cannot parse SurvSHAP result. Unexpected structure: ", class(result)[1])
}

.df_to_long <- function(df, times, obs_label) {
  df <- df[, !names(df) %in% c("times", "time", "_times_", "id", "B"),
           drop = FALSE]
  
  n_rows <- nrow(df)
  t_vec <- if (!is.null(times) && length(times) == n_rows) {
    times
  } else {
    rn <- rownames(df)
    t_parsed <- suppressWarnings(as.numeric(sub("^t=", "", rn)))
    if (all(!is.na(t_parsed))) t_parsed else seq_len(n_rows)
  }
  
  df_long <- tidyr::pivot_longer(
    cbind(data.frame(.time = t_vec, stringsAsFactors = FALSE), df),
    cols = -".time", names_to = "feature", values_to = "shap_value"
  )
  names(df_long)[names(df_long) == ".time"] <- "time"
  df_long$observation <- obs_label
  as.data.frame(df_long)
}

.generate_shap_plots <- function(shap_long, n_top, bar_col, model_id, type) {
  feat_imp <- shap_long %>%
    dplyr::group_by(feature) %>%
    dplyr::summarise(mean_abs = mean(abs(shap_value), na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(mean_abs)) %>%
    dplyr::slice(seq_len(min(n_top, dplyr::n())))
  
  feat_imp$feature <- factor(feat_imp$feature, levels = rev(feat_imp$feature))
  
  n_obs_used <- length(unique(shap_long$observation))
  title_text <- sprintf("SurvSHAP Importance (%s mode, n=%d): %s",
                        toupper(type), n_obs_used, model_id)
  
  p_bar <- ggplot2::ggplot(feat_imp, ggplot2::aes(x = feature, y = mean_abs)) +
    ggplot2::geom_bar(stat = "identity", fill = bar_col, width = 0.7) +
    ggplot2::coord_flip() +
    ggplot2::labs(title = title_text, x = "Feature", y = "Mean |SHAP|") +
    ggprism::theme_prism()
  
  if (!all(is.na(shap_long$time))) {
    top_feats  <- feat_imp$feature
    line_data  <- shap_long %>%
      dplyr::filter(feature %in% top_feats) %>%
      dplyr::group_by(feature, time) %>%
      dplyr::summarise(mean_shap = mean(shap_value, na.rm = TRUE),
                       .groups = "drop")
    
    p_line <- ggplot2::ggplot(line_data,
                              ggplot2::aes(x = time, y = mean_shap, color = feature)) +
      ggplot2::geom_line(linewidth = 1) +
      ggplot2::geom_point(size = 1.5) +
      ggplot2::labs(title = "SHAP Dynamics over Time",
                    x = "Time", y = "Average SHAP Value") +
      ggprism::theme_prism()
  } else {
    p_line <- NULL
  }
  
  list(bar_plot = p_bar, line_plot = p_line)
}

.prognosis_optional_packages <- c(
  "mlr3", "mlr3proba", "mlr3tuning", "mlr3learners",
  "mlr3extralearners", "survival", "tidyverse", "paradox", "data.table"
)

.check_prognosis_packages <- function() {
  missing <- .prognosis_optional_packages[
    !vapply(.prognosis_optional_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing) > 0) {
    stop(
      "Missing packages required for PrognosiX framework: ",
      paste(missing, collapse = ", "),
      ". Install them before using prognosis-related functions."
    )
  }
  invisible(TRUE)
}

# Extractor for predicted survival probabilities from mlr3 distribution objects
.extract_surv_prob <- function(distr, time_point, task) {
  if (inherits(distr, "Matdist") || is.environment(distr)) {
    if (!is.null(distr$survival)) {
      sp <- distr$survival(time_point)
      return(if (is.matrix(sp)) as.numeric(sp) else sp)
    } else if (!is.null(distr$cdf)) {
      sp <- 1 - distr$cdf(time_point)
      return(if (is.matrix(sp)) as.numeric(sp) else sp)
    }
    warning("No survival or cdf method in distr object.")
    return(NULL)
  } else if (is.matrix(distr) || is.array(distr)) {
    times <- attr(distr, "times")
    if (is.null(times)) {
      data_tmp <- as.data.frame(task$data())
      times <- sort(unique(data_tmp[[task$target_names[1L]]][data_tmp[[task$target_names[2L]]] == 1]))
    }
    t_idx <- which.min(abs(times - time_point))
    sp <- if (length(dim(distr)) == 2L) distr[, t_idx] else distr[, t_idx, 1L]
    return(as.numeric(sp))
  }
  warning("Unknown distr type")
  NULL
}


# ------------------------------------------------------------------------------
#  Static registry (only knowledge that cannot be read from the learner itself)
#    Availability, predict types and required parameters are probed dynamically
#    from the installed mlr3 stack, so they always match the user's versions.
# ------------------------------------------------------------------------------
.surv_learner_registry <- function() {
  d <- function(id, family, recommended = FALSE, scale = FALSE, note = "") {
    data.frame(id = id, family = family, recommended = recommended,
               scale = scale, note = note, stringsAsFactors = FALSE)
  }
  do.call(rbind, list(
    # --- baselines (no covariates: C-index is 0.5 by construction) -----------
    d("surv.kaplan", "Baseline", TRUE,  note = "Reference only; ignores covariates"),
    d("surv.nelson", "Baseline", FALSE, note = "Reference only; ignores covariates"),
    # --- Cox / penalised Cox --------------------------------------------------
    d("surv.coxph",        "Cox",       TRUE,  note = "Interpretable reference model"),
    d("surv.cv_glmnet",    "Penalised", TRUE,  note = "Lasso/elastic net with built-in lambda CV; predicts with lambda.min (default lambda.1se often gives a null model on small cohorts)"),
    d("surv.glmnet",       "Penalised", FALSE, note = "Predicts at s = 0.01 unless tuned; prefer surv.cv_glmnet"),
    d("surv.penalized",    "Penalised", FALSE, note = "standardize = TRUE and lambda1 = 1 by default (package defaults: FALSE and 0 = plain Cox)"),
    d("surv.cv_ncvsurv",   "Penalised", FALSE, note = "MCP/SCAD/lasso"),
    d("surv.priority_lasso","Penalised",FALSE, note = "Requires user-defined `blocks`; not supported generically"),
    # --- boosting --------------------------------------------------------------
    d("surv.glmboost",     "Boosting",  TRUE,  note = "Linear boosting; stable for small n"),
    d("surv.coxboost",     "Boosting",  TRUE,  note = "CoxBoost"),
    d("surv.cv_coxboost",  "Boosting",  FALSE, note = "CoxBoost with internal CV"),
    d("surv.mboost",       "Boosting",  FALSE),
    d("surv.gamboost",     "Boosting",  FALSE),
    d("surv.blackboost",   "Boosting",  FALSE),
    d("surv.gbm",          "Boosting",  FALSE, note = "No distr prediction: no calibration/Brier/DCA"),
    d("surv.xgboost.cox",  "Boosting",  FALSE, note = "Numeric features only (factors are encoded)"),
    d("surv.xgboost.aft",  "Boosting",  FALSE, note = "No distr prediction: no calibration/Brier/DCA"),
    # --- forests / trees -------------------------------------------------------
    d("surv.ranger",       "Forest",    TRUE),
    d("surv.rfsrc",        "Forest",    TRUE),
    d("surv.aorsf",        "Forest",    TRUE,  note = "Oblique forest; often strong with few events"),
    d("surv.cforest",      "Forest",    FALSE),
    d("surv.ctree",        "Tree",      FALSE),
    d("surv.rpart",        "Tree",      FALSE, note = "No distr prediction: no calibration/Brier/DCA"),
    d("surv.blockforest",  "Forest",    FALSE, note = "Needs feature blocks: set options(icare.block_rules = c(Block = 'regex', ...))"),
    # --- parametric / flexible -------------------------------------------------
    d("surv.flexreg",      "Parametric",FALSE, scale = TRUE),
    d("surv.flexspline",   "Parametric",FALSE, scale = TRUE, note = "optim() fails easily with collinear features"),
    d("surv.gam.cox",      "Parametric",FALSE),
    # --- other -----------------------------------------------------------------
    d("surv.svm",          "SVM",       FALSE, scale = TRUE, note = "No distr prediction; rarely useful for small n"),
    d("surv.survdnn",      "NeuralNet", FALSE, scale = TRUE, note = "Needs survdnn + torch + libtorch (torch::install_torch()); torch RNG is separate from set.seed(); unstable for small n"),
    d("surv.bart",         "Bayesian",  FALSE, note = "MCMC; slow")
  ))
}


# Probe one learner against the INSTALLED mlr3 stack.
.surv_probe_learner <- function(id) {
  suppressWarnings(requireNamespace("mlr3extralearners", quietly = TRUE))
  lrn_obj <- tryCatch(mlr3::lrn(id), error = function(e) NULL)
  if (is.null(lrn_obj)) {
    return(list(registered = FALSE, missing_pkgs = character(0),
                required_params = character(0), has_distr = NA, tier = "unavailable"))
  }
  pk   <- setdiff(lrn_obj$packages, c("mlr3", "mlr3proba", "mlr3extralearners"))
  miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
  # surv.survdnn: the torch R package alone is not enough, libtorch must be downloaded
  # once; without it the learner is "registered" but fails at train time.
  if (identical(id, "surv.survdnn") && !length(miss) &&
      !isTRUE(tryCatch(torch::torch_is_installed(), error = function(e) FALSE))) {
    miss <- "libtorch (run torch::install_torch() once)"
  }
  req  <- tryCatch(lrn_obj$param_set$ids(tags = "required"), error = function(e) character(0))
  # surv.blockforest: `blocks` is built from options(icare.block_rules) in surv_get_learner()
  if (identical(id, "surv.blockforest") && !is.null(getOption("icare.block_rules"))) {
    req <- setdiff(req, "blocks")
  }
  has_distr <- "distr" %in% lrn_obj$predict_types
  list(registered = TRUE, missing_pkgs = miss, required_params = req,
       has_distr = has_distr,
       tier = if (has_distr) "full" else "rank_only")
}

#' List the 30 supported survival learners and whether they can be used here
#'
#' @param only_usable Logical. If TRUE, return only learners that are installed
#'   and need no manual parameters.
#' @param ids Optional character vector restricting the listing (faster).
#' @return A data.frame: id, family, recommended, tier ("full" = survival
#'   probabilities available, so calibration/Brier/DCA work; "rank_only" =
#'   discrimination only), status, problem, note.
#' @export
surv_list_learners <- function(only_usable = FALSE, ids = NULL) {
  reg <- .surv_learner_registry()
  if (!is.null(ids)) reg <- reg[reg$id %in% ids, , drop = FALSE]
  rows <- lapply(seq_len(nrow(reg)), function(i) {
    pr <- .surv_probe_learner(reg$id[i])
    status <- "OK"; problem <- ""
    if (!pr$registered) {
      status <- "NOT_INSTALLED"
      problem <- "learner not registered; install mlr3extralearners"
    } else if (length(pr$missing_pkgs)) {
      status <- "NOT_INSTALLED"
      problem <- paste("missing package(s):", paste(pr$missing_pkgs, collapse = ", "))
    } else if (length(pr$required_params)) {
      status <- "NEEDS_MANUAL_PARAMS"
      problem <- paste("required parameter(s):", paste(pr$required_params, collapse = ", "))
    }
    data.frame(id = reg$id[i], family = reg$family[i], recommended = reg$recommended[i],
               tier = pr$tier, status = status, problem = problem,
               note = reg$note[i], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (only_usable) out <- out[out$status == "OK", , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Default learner set for small clinical cohorts (installed ones only)
#' @export
surv_default_learner_ids <- function() {
  reg <- .surv_learner_registry()
  ll  <- surv_list_learners(ids = reg$id[reg$recommended])
  ll$id[ll$status == "OK"]
}

# Prefix mlr3pipelines puts on the inner learner's parameters inside a graph:
# "<PipeOpLearner id>."  (empty string for a plain learner)
.graph_learner_prefix <- function(learner) {
  if (!inherits(learner, "GraphLearner")) return("")
  po_l <- Filter(function(p) inherits(p, "PipeOpLearner"), learner$graph$pipeops)
  if (length(po_l) == 0L) return("")
  paste0(po_l[[1L]]$id, ".")
}


# ------------------------------------------------------------------------------
#  Search spaces  -- overrides surv_get_search_space() in prognosis_02_framework.R
#    Spaces are stored as NAMED LISTS OF DOMAINS (p_int / p_dbl / ...). A ParamSet is
#    built with do.call(paradox::ps, defs) only when needed, so a GraphLearner prefix
#    can be added by renaming the list -- no write to ParamSet$params (read-only in
#    paradox >= 1.0, which caused "params is read-only").
#    Every name / type / level was checked against the learner's own ParamSet in
#    mlr3extralearners / mlr3proba (main branch).
# ------------------------------------------------------------------------------
.surv_space_defs <- function(learner_id, object = NULL) {
  p_int <- paradox::p_int; p_dbl <- paradox::p_dbl
  p_fct <- paradox::p_fct; p_lgl <- paradox::p_lgl
  task  <- if (!is.null(object)) surv_extract_task(object) else NULL
  p <- if (!is.null(task)) length(task$feature_names) else 100L
  n <- if (!is.null(task)) task$nrow else 200L
  
  # Leaf-size range that scales with sample size (avoids near-memorising trees)
  nd_lo <- max(3L, as.integer(floor(n * 0.02)))
  nd_hi <- max(20L, as.integer(floor(n * 0.20)))
  # gbm needs nrow * bag.fraction > 2 * n.minobsinnode + 1 (bag.fraction 0.5, CV 80%)
  nmo_hi <- max(3L, min(15L, as.integer(floor(n * 0.8 * 0.5 / 2)) - 1L))
  
  spaces <- list(
    # --- Forests / trees -------------------------------------------------------
    "surv.ranger" = list(num.trees = p_int(200, 1000), mtry.ratio = p_dbl(0.1, 0.8),
                         min.node.size = p_int(nd_lo, nd_hi),
                         splitrule = p_fct(c("logrank", "extratrees"))),
    "surv.rfsrc"  = list(ntree = p_int(100, 1000),
                         mtry = p_int(1, max(2L, min(p, as.integer(floor(sqrt(p) * 2))))),
                         nodesize = p_int(nd_lo, nd_hi),
                         splitrule = p_fct(c("logrank", "bs.gradient"))),   # "random" is not a level
    "surv.aorsf"  = list(n_tree = p_int(100, 500), leaf_min_events = p_int(1, 5),
                         split_min_events = p_int(6, 20)),
    "surv.cforest"= list(ntree = p_int(100, 500), mtryratio = p_dbl(0.1, 0.8),
                         mincriterion = p_dbl(0.5, 0.99)),
    "surv.ctree"  = list(mincriterion = p_dbl(0.5, 0.99), minsplit = p_int(2, 30),
                         minbucket = p_int(1, 20)),
    "surv.rpart"  = list(cp = p_dbl(1e-4, 0.1, logscale = TRUE), maxdepth = p_int(1, 30)),
    "surv.bart"   = list(ntree = p_int(20, 200), k = p_dbl(1, 3), power = p_dbl(1, 3)),  # was num_trees
    "surv.blockforest" = list(),   # blocks are fixed by options(icare.block_rules); no tuning space
    
    # --- Boosting ---------------------------------------------------------------
    "surv.xgboost.cox" = list(nrounds = p_int(50, 500),
                              learning_rate = p_dbl(1e-3, 0.3, logscale = TRUE),    # was eta
                              max_depth = p_int(2, 6), subsample = p_dbl(0.5, 1)),
    "surv.xgboost.aft" = list(nrounds = p_int(50, 500),
                              learning_rate = p_dbl(1e-3, 0.3, logscale = TRUE),    # was eta
                              aft_loss_distribution = p_fct(c("normal", "logistic")),
                              max_depth = p_int(2, 6)),
    "surv.gbm"       = list(n.trees = p_int(100, 1000), interaction.depth = p_int(1, 5),
                            shrinkage = p_dbl(1e-3, 0.1, logscale = TRUE),
                            n.minobsinnode = p_int(2, nmo_hi)),
    "surv.mboost"    = list(mstop = p_int(50, 500), nu = p_dbl(0.01, 0.2),
                            baselearner = p_fct(c("bbs", "bols", "btree"))),
    "surv.blackboost"= list(mstop = p_int(50, 500), maxdepth = p_int(2, 8), nu = p_dbl(0.01, 0.2)),
    "surv.gamboost"  = list(mstop = p_int(50, 500), nu = p_dbl(0.01, 0.2)),
    "surv.glmboost"  = list(mstop = p_int(50, 500), nu = p_dbl(0.01, 0.2)),
    "surv.coxboost"  = list(stepno = p_int(10, 100), penalty = p_dbl(1, 50, logscale = TRUE)),
    # numeric `penalty` is silently ignored by this learner (only the string "optimCoxBoostPenalty" is read)
    "surv.cv_coxboost" = list(maxstepno = p_int(50, 200)),
    
    # --- Penalised regression ---------------------------------------------------
    # predictions use the predict-time `s` (default 0.01), so tune `s`, not the train-time `lambda`
    "surv.glmnet"    = list(alpha = p_dbl(0, 1), s = p_dbl(1e-4, 1, logscale = TRUE)),
    "surv.cv_glmnet" = list(alpha = p_dbl(0, 1)),
    "surv.penalized" = list(lambda1 = p_dbl(0.01, 20, logscale = TRUE),          # log scale needs lower > 0
                            lambda2 = p_dbl(0.01, 20, logscale = TRUE)),
    "surv.priority_lasso" = list(),  # needs `blocks`; block1.penalization is logical, not numeric
    "surv.cv_ncvsurv"= list(penalty = p_fct(c("MCP", "SCAD", "lasso")), alpha = p_dbl(0.1, 1)),
    "surv.coxph"     = list(ties = p_fct(c("efron", "breslow"))),
    
    # --- Parametric / flexible --------------------------------------------------
    "surv.flexreg"   = list(dist = p_fct(c("weibull", "gengamma", "genf", "gompertz"))),
    # few knots and no "normal" scale: wider spaces make optim() fail on small cohorts
    "surv.flexspline"= list(k = p_int(0, 1), scale = p_fct(c("hazard", "odds"))),
    "surv.gam.cox"   = list(select = p_lgl()),
    
    # --- Other ------------------------------------------------------------------
    # svm: the learner passes `gamma` for regression/vanbelle types and ignores `mu`
    # except for type = "hybrid"; so tune gamma, keep type = "regression".
    "surv.svm"       = list(gamma = p_dbl(0.01, 10, logscale = TRUE)),
    "surv.survdnn"   = list(epochs = p_int(30, 200), lr = p_dbl(1e-4, 1e-2, logscale = TRUE),
                            dropout = p_dbl(0, 0.5)),                             # batch_size does not exist
    "surv.kaplan"    = list(),
    "surv.nelson"    = list()
  )
  if (learner_id %in% names(spaces)) spaces[[learner_id]] else NULL
}

# Add the GraphLearner prefix to a USER-SUPPLIED ParamSet (rare path). Uses a
# ParamSetCollection, which is exactly how graphs prefix parameters internally.
.prefix_paramset <- function(ps_obj, prefix) {
  tryCatch({
    ps2 <- ps_obj$clone(deep = TRUE)
    ps2$set_id <- sub("\\.$", "", prefix)
    paradox::ParamSetCollection$new(list(ps2))
  }, error = function(e) {
    stop(sprintf("Cannot add GraphLearner prefix '%s' to the supplied search_space (%s). Supply it with prefixed names instead, e.g. '%s%s'.",
                 prefix, conditionMessage(e), prefix, ps_obj$ids()[1L]), call. = FALSE)
  })
}


#' Smoke-test learners on your data before benchmarking
#'
#' Trains each usable learner on a 70\% split, predicts the rest and reports
#' status, C-index, run time and (optionally) whether hyper-parameter tuning
#' runs. The single-split C-index is NOISY; use it only to see what runs.
#'
#' @param task A TaskSurv (or PrognosiX). If NULL, survival::lung is used as a built-in demo.
#' @param learner_ids Character vector; default = all 30.
#' @param tune_check If TRUE, also run a 2-evaluation tuning to verify that the
#'   search space matches the learner (catches wrong parameter names).
#' @param seed Integer. Random seed used for reproducibility.
#' @return data.frame: learner, tier, status, tune, cindex, sec, note.
#' @export
surv_check_learners <- function(task = NULL, learner_ids = NULL, tune_check = FALSE, seed = 1) {
  if (is.null(task)) {
    message("[check] No task supplied: using survival::lung (complete cases, sex as factor).")
    d <- survival::lung
    d$status <- d$status - 1L
    d$sex    <- factor(d$sex, levels = c(1, 2), labels = c("Male", "Female"))
    d$inst   <- NULL
    d <- d[stats::complete.cases(d), ]
    task <- surv_create_surv_task(d, time_col = "time", event_col = "status")
  }
  task <- surv_extract_task(task)
  ll <- surv_list_learners()
  if (is.null(learner_ids)) learner_ids <- ll$id
  
  set.seed(seed)
  idx  <- sample(task$nrow)
  n_tr <- floor(0.7 * task$nrow)
  tr <- task$clone(deep = TRUE)$filter(idx[seq_len(n_tr)])
  te <- task$clone(deep = TRUE)$filter(idx[-seq_len(n_tr)])
  
  one <- function(id) {
    meta <- ll[ll$id == id, , drop = FALSE]
    if (nrow(meta) == 0L) meta <- data.frame(tier = NA_character_, status = "OK", problem = "", stringsAsFactors = FALSE)
    if (meta$status != "OK") {
      return(data.frame(learner = id, tier = meta$tier, status = "SKIP", tune = NA,
                        cindex = NA_real_, sec = 0, note = meta$problem, stringsAsFactors = FALSE))
    }
    t0 <- Sys.time()
    res <- tryCatch({
      lrn_obj <- surv_get_learner(id, tr)
      lrn_obj$train(tr)
      list(status = "OK",
           cindex = as.numeric(lrn_obj$predict(te)$score(mlr3::msr("surv.cindex"))),
           note = "")
    }, error = function(e) list(status = "FAIL", cindex = NA_real_,
                                note = substr(gsub("\\s+", " ", conditionMessage(e)), 1, 110)))
    sec <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
    
    tune_ok <- NA
    if (tune_check && res$status == "OK") {
      tune_ok <- tryCatch({
        suppressMessages(surv_train_and_tune(tr, id, tuning_budget = 2,
                                             resampling = mlr3::rsmp("cv", folds = 2)))
        "OK"
      }, error = function(e) paste("FAIL:", substr(gsub("\\s+", " ", conditionMessage(e)), 1, 80)))
    }
    data.frame(learner = id, tier = meta$tier, status = res$status, tune = tune_ok,
               cindex = round(res$cindex, 3), sec = sec, note = res$note, stringsAsFactors = FALSE)
  }
  
  out <- do.call(rbind, lapply(learner_ids, function(id) suppressMessages(one(id))))
  rownames(out) <- NULL
  message("\nOK = trains and predicts. tier 'rank_only' learners cannot feed calibration/Brier/DCA.\n",
          "Single-split C-index is noisy: do not rank learners with it.")
  out
}


# ==============================================================================
# surv_report_utils.R
# Add-on reporting utilities for the PrognosiX framework.
# Source AFTER prognosis_02_framework.R (uses surv_extract_task / PrognosiX).
#
# Provides:
#   surv_cohort_summary()  -- cohort description incl. reverse-KM median follow-up
#   surv_cindex_ci()       -- Harrell's / Uno's C-index with 95% CI
#
# Design notes:
#   * No silent auto-flip: C < 0.5 is reported as-is with a warning. Set
#     flip_below_0.5 = TRUE to reproduce the 1 - C behavior of the draft file.
#   * Uno's C defaults to mlr3proba's native measure (weight_meth = "G2"),
#     which is dependency-free but has no SE; use_survC1 = TRUE switches to
#     survC1::Inf.Cval() to obtain SE and a CI.
# ==============================================================================

# ------------------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------------------

#' @keywords internal
.coerce_status01 <- function(status, arg = "status") {
  if (is.factor(status)) {
    lvls <- levels(status)
    if (setequal(lvls, c("0", "1"))) {
      status <- as.numeric(as.character(status))
    } else {
      stop(sprintf("'%s' factor must have levels '0' and '1'.", arg), call. = FALSE)
    }
  } else if (is.logical(status)) {
    status <- as.numeric(status)
  } else if (!is.numeric(status)) {
    stop(sprintf("'%s' must be numeric (0/1), logical, or a factor with levels '0'/'1'.", arg),
         call. = FALSE)
  } else {
    status <- as.numeric(status)
  }
  ok <- !is.na(status)
  if (any(!is.finite(status[ok])) || any(!(status[ok] %in% c(0, 1)))) {
    stop(sprintf("'%s' must contain only 0 (censored) and 1 (event).", arg), call. = FALSE)
  }
  status
}

#' @keywords internal
.validate_surv <- function(time, status, risk = NULL) {
  if (length(time) != length(status))
    stop("'time' and 'status' must have the same length.", call. = FALSE)
  if (!is.numeric(time))
    stop("'time' must be a numeric vector.", call. = FALSE)
  time <- as.numeric(time)
  if (any(is.infinite(time[!is.na(time)])))
    stop("'time' contains infinite values.", call. = FALSE)
  if (any(time[!is.na(time)] < 0))
    stop("'time' must be non-negative (>= 0).", call. = FALSE)
  
  status <- .coerce_status01(status)
  
  if (!is.null(risk)) {
    if (length(risk) != length(time))
      stop("'risk' must have the same length as 'time'.", call. = FALSE)
    risk <- as.numeric(risk)
    keep <- stats::complete.cases(time, status, risk)
  } else {
    keep <- stats::complete.cases(time, status)
  }
  
  out <- list(
    time       = time[keep],
    status     = status[keep],
    n_total    = length(time),
    n_used     = sum(keep),
    n_excluded = length(time) - sum(keep)
  )
  if (!is.null(risk)) out$risk <- risk[keep]
  out
}

#' @keywords internal
.cindex_ci_bounds <- function(cindex, se, ci_method) {
  if (is.na(cindex) || is.na(se) || !is.finite(cindex) ||
      !is.finite(se) || se < 0) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  if (ci_method == "logit" && cindex > 0 && cindex < 1) {
    logit_c  <- stats::qlogis(cindex)
    se_logit <- se / (cindex * (1 - cindex))
    return(c(lower = max(0, stats::plogis(logit_c - 1.96 * se_logit)),
             upper = min(1, stats::plogis(logit_c + 1.96 * se_logit))))
  }
  c(lower = max(0, cindex - 1.96 * se),
    upper = min(1, cindex + 1.96 * se))
}

#' @keywords internal
.apply_cindex_flip <- function(cindex, flip, label) {
  if (!is.na(cindex) && cindex < 0.5) {
    if (isTRUE(flip)) {
      warning(sprintf(
        "%s = %.4f < 0.5; flipped to 1 - C = %.4f. The risk-score orientation is likely reversed.",
        label, cindex, 1 - cindex), call. = FALSE)
      return(list(cindex = 1 - cindex, flipped = TRUE))
    }
    warning(sprintf(
      "%s = %.4f < 0.5; reported as-is. Check the risk-score orientation (or set flip_below_0.5 = TRUE).",
      label, cindex), call. = FALSE)
  }
  list(cindex = cindex, flipped = FALSE)
}

#' @keywords internal
.make_cindex_row <- function(method, cindex, se, n_total, n_used,
                             events_used, ci_method) {
  bounds <- .cindex_ci_bounds(cindex, se, ci_method)
  data.frame(
    method            = method,
    cindex            = cindex,
    se                = se,
    lower             = unname(bounds["lower"]),
    upper             = unname(bounds["upper"]),
    ci_method         = ci_method,
    n_total           = as.integer(n_total),
    n_used            = as.integer(n_used),
    events_used       = as.integer(events_used),
    stringsAsFactors  = FALSE
  )
}

# ------------------------------------------------------------------------------
# Public functions
# ------------------------------------------------------------------------------

#' Summarize a Survival Cohort
#'
#' Reports sample size, event/censoring counts, censoring proportion, median
#' observed time, and reverse Kaplan-Meier median follow-up (censoring treated
#' as the event) on complete \code{(time, status)} pairs.
#'
#' @param object A \code{TaskSurv}, \code{PrognosiX}, or data frame.
#' @param time_col,status_col Required when \code{object} is a data frame;
#'   ignored otherwise (column names are taken from the object).
#' @param time_unit Optional label for the time unit (e.g. \code{"days"}).
#'
#' @return Single-row \code{data.frame}.
#' @export
#'
#' @examples
#' \dontrun{
#' veteran <- survival::veteran
#' task <- surv_create_surv_task(veteran, time_col = "time", event_col = "status")
#' surv_cohort_summary(task, time_unit = "days")
#' }
surv_cohort_summary <- function(object, time_col = NULL, status_col = NULL,
                                time_unit = NULL) {
  if (!requireNamespace("survival", quietly = TRUE))
    stop("Package 'survival' is required.")
  
  if (inherits(object, "TaskSurv")) {
    df <- as.data.frame(object$data())
    time_col   <- object$target_names[1L]
    status_col <- object$target_names[2L]
  } else if (inherits(object, "PrognosiX")) {
    df <- as.data.frame(object@survival.data)
    time_col   <- object@time_col
    status_col <- object@status_col
  } else if (is.data.frame(object)) {
    if (is.null(time_col) || is.null(status_col))
      stop("For data.frame input, 'time_col' and 'status_col' are required.")
    df <- object
  } else {
    stop("object must be a TaskSurv, PrognosiX, or data.frame.")
  }
  
  x <- .validate_surv(df[[time_col]], df[[status_col]])
  
  # Reverse KM: censoring indicator as the event; median = median follow-up
  rev_km_med <- NA_real_
  if (sum(x$status == 0L) >= 2L) {
    fit <- tryCatch(
      survival::survfit(survival::Surv(x$time, as.numeric(x$status == 0L)) ~ 1),
      error = function(e) NULL
    )
    if (!is.null(fit)) {
      q <- tryCatch(stats::quantile(fit, probs = 0.5, conf.int = FALSE),
                    error = function(e) NULL)
      if (!is.null(q)) {
        rev_km_med <- if (is.list(q) && !is.null(q$quantile)) {
          unname(q$quantile[1L])
        } else {
          unname(as.numeric(q)[1L])
        }
      }
    }
  }
  
  n_events   <- sum(x$status == 1L)
  n_censored <- sum(x$status == 0L)
  
  out <- data.frame(
    time_unit             = if (is.null(time_unit)) NA_character_ else as.character(time_unit)[1L],
    n_total               = x$n_total,
    n_used                = x$n_used,
    n_excluded_na         = x$n_excluded,
    events                = n_events,
    censored              = n_censored,
    censoring_rate        = if (x$n_used > 0L) round(n_censored / x$n_used, 4) else NA_real_,
    median_observed_time  = if (x$n_used > 0L) stats::median(x$time) else NA_real_,
    reverse_km_median_fup = rev_km_med,
    stringsAsFactors      = FALSE
  )
  
  message(sprintf(
    "[[OK]] Cohort summary: N=%d, events=%d (%.1f%%), median observed time=%.1f%s",
    out$n_used, out$events,
    if (x$n_used > 0L) 100 * n_events / x$n_used else NA_real_,
    out$median_observed_time,
    if (is.null(time_unit)) "" else paste0(" ", time_unit)
  ))
  out
}

#' C-index with 95\% Confidence Interval
#'
#' Evaluates a trained survival learner and calculates Harrell's and/or
#' Uno's C-index. Supports independent validation data and explicitly
#' separates the evaluation task from the training task required for
#' G2-weighted Uno's C-index.
#'
#' @param learner A trained mlr3 survival learner with task_type = "surv".
#'   Pipeline learners such as GraphLearner are supported.
#' @param object The evaluation dataset, supplied as a TaskSurv or PrognosiX
#'   object. Predictions and C-index evaluation are performed on this object.
#' @param method C-index method: "harrell" (default), "uno", or "both".
#' @param ci_method Confidence interval method: "logit" (default) or "wald".
#' @param flip_below_0.5 Logical. If TRUE, values below 0.5 are converted
#'   to 1 - C, with a warning. Defaults to FALSE.
#' @param tau Positive finite truncation time for Uno's C-index. Used only when
#'   use_survC1 = TRUE (ignored, with a message, for the G2 pathway). If NULL,
#'   90\% of the maximum observed event time in the evaluation data is used.
#'   When comparing several datasets, fix tau explicitly so that the
#'   estimates are comparable.
#' @param itr Number of bootstrap replicates for estimating the standard
#'   error of Uno's C-index when use_survC1 = TRUE. Must be an integer
#'   greater than or equal to 10.
#' @param use_survC1 Logical. If TRUE, uses survC1::Est.Cval() and
#'   bootstrap standard error estimation. If FALSE, uses mlr3proba's
#'   G2-weighted C-index. The G2 implementation reports a point estimate
#'   only; its standard error and confidence interval are NA.
#' @param train_object The original model-training dataset, supplied as
#'   a TaskSurv or PrognosiX object. Required when method includes "uno"
#'   and use_survC1 = FALSE. It must represent the data used to train
#'   learner, not the evaluation dataset. To report apparent (training-set)
#'   performance, pass the same object for object and train_object.
#' @param seed Optional non-negative integer. If supplied, the Uno bootstrap
#'   (use_survC1 = TRUE) is reproducible, and the caller's random number
#'   generator state is restored on exit. If NULL (default), the current
#'   random number stream is used and left untouched.
#'
#' @details
#' Harrell's C-index is calculated using survival::concordance().
#' Higher `crank` values are interpreted as higher predicted risk.
#'
#' For the G2-weighted Uno estimator, mlr3proba requires the original
#' training task and its training row IDs to estimate the censoring
#' distribution. The evaluation task is used for predictions, whereas
#' train_object is supplied to the scoring method as task and train_set.
#'
#' When use_survC1 = TRUE, Uno's C-index and its bootstrap standard error
#' are calculated using survC1::Est.Cval(). The bootstrap resamples the
#' evaluation observations while the fitted risk scores stay fixed. A
#' bootstrap standard error is reported only when the point estimate is
#' finite and at least 50\% of the requested replicates are valid. This is
#' a separate estimation pathway and should not be assumed to be numerically
#' identical to the mlr3proba G2 estimator.
#'
#' The function currently supports right-censored survival outcomes with
#' one time column and one event indicator column.
#'
#' If a requested estimator fails, a warning is issued and its row is
#' returned with NA values, so that the other requested estimator is kept.
#'
#' @return A data.frame with one row per requested method and columns:
#'   method, cindex, se, lower, upper, ci_method, n_total, n_used,
#'   and events_used.
#'
#' @export
#'
#' @examples
#' \donttest{
#' veteran <- survival::veteran
#' set.seed(1)
#' idx <- sample(seq_len(nrow(veteran)), size = floor(0.7 * nrow(veteran)))
#' train_task <- surv_create_surv_task(
#'   veteran[idx, ], time_col = "time", event_col = "status"
#' )
#' test_task <- surv_create_surv_task(
#'   veteran[-idx, ], time_col = "time", event_col = "status"
#' )
#'
#' learner <- surv_get_learner("surv.coxph", train_task)
#' learner$train(train_task)
#'
#' # Harrell's C-index with confidence interval
#' surv_cindex_ci(learner, test_task, method = "harrell")
#'
#' # Harrell and G2-weighted Uno point estimates
#' surv_cindex_ci(
#'   learner,
#'   object = test_task,
#'   method = "both",
#'   train_object = train_task
#' )
#'
#' # Uno via survC1 with a reproducible bootstrap standard error
#' if (requireNamespace("survC1", quietly = TRUE)) {
#'   surv_cindex_ci(
#'     learner,
#'     object = test_task,
#'     method = "uno",
#'     use_survC1 = TRUE,
#'     itr = 100,
#'     seed = 1
#'   )
#' }
#' }
surv_cindex_ci <- function(
    learner,
    object,
    method = c("harrell", "uno", "both"),
    ci_method = c("logit", "wald"),
    flip_below_0.5 = FALSE,
    tau = NULL,
    itr = 500,
    use_survC1 = FALSE,
    train_object = NULL,
    seed = NULL
) {
  
  # ------------------------------------------------------------------------
  # 1. Validate inputs
  # ------------------------------------------------------------------------
  
  if (!inherits(learner, "Learner") ||
      !identical(learner$task_type, "surv")) {
    stop(
      "`learner` must be an mlr3 survival learner with task_type = 'surv'.",
      call. = FALSE
    )
  }
  
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  
  if (!requireNamespace("mlr3", quietly = TRUE)) {
    stop("Package 'mlr3' is required.", call. = FALSE)
  }
  
  if (!is.logical(flip_below_0.5) ||
      length(flip_below_0.5) != 1L ||
      is.na(flip_below_0.5)) {
    stop("`flip_below_0.5` must be TRUE or FALSE.", call. = FALSE)
  }
  
  if (!is.logical(use_survC1) ||
      length(use_survC1) != 1L ||
      is.na(use_survC1)) {
    stop("`use_survC1` must be TRUE or FALSE.", call. = FALSE)
  }
  
  method <- match.arg(method)
  ci_method <- match.arg(ci_method)
  
  if (!is.numeric(itr) ||
      length(itr) != 1L ||
      is.na(itr) ||
      !is.finite(itr) ||
      itr < 10 ||
      itr != floor(itr) ||
      itr > .Machine$integer.max) {
    stop(
      "`itr` must be a finite integer greater than or equal to 10.",
      call. = FALSE
    )
  }
  
  itr <- as.integer(itr)
  
  if (!is.null(tau)) {
    if (!is.numeric(tau) ||
        length(tau) != 1L ||
        is.na(tau) ||
        !is.finite(tau) ||
        tau <= 0) {
      stop("`tau` must be NULL or a positive finite number.",
           call. = FALSE)
    }
    tau <- as.numeric(tau)
  }
  
  if (!is.null(seed)) {
    if (!is.numeric(seed) ||
        length(seed) != 1L ||
        is.na(seed) ||
        !is.finite(seed) ||
        seed < 0 ||
        seed != floor(seed) ||
        seed > .Machine$integer.max) {
      stop(
        "`seed` must be NULL or a non-negative integer within the valid R integer range.",
        call. = FALSE
      )
    }
    seed <- as.integer(seed)
  }
  
  if (!is.null(tau) && !use_survC1 && method != "harrell") {
    message("[Uno] `tau` is ignored when use_survC1 = FALSE (G2 pathway).")
  }
  
  # ------------------------------------------------------------------------
  # 2. Extract evaluation task and predict
  # ------------------------------------------------------------------------
  
  task <- surv_extract_task(object)
  
  if (!inherits(task, "TaskSurv")) {
    stop("`object` must resolve to a valid TaskSurv.", call. = FALSE)
  }
  
  if (task$nrow < 2L) {
    stop("The evaluation task must contain at least two observations.",
         call. = FALSE)
  }
  
  pred <- tryCatch(
    learner$predict(task),
    error = function(e) {
      stop(
        "Prediction failed on the evaluation task: ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  
  risk <- pred$crank
  
  if (is.null(risk) || !is.numeric(risk)) {
    stop(
      "The learner prediction must provide a numeric `crank` risk score.",
      call. = FALSE
    )
  }
  
  risk <- as.numeric(risk)
  
  if (length(risk) != task$nrow) {
    stop(
      "The number of predicted risk scores does not match the evaluation task.",
      call. = FALSE
    )
  }
  
  # ------------------------------------------------------------------------
  # 3. Extract and validate evaluation outcomes
  # ------------------------------------------------------------------------
  
  target_names <- task$target_names
  
  if (length(target_names) != 2L) {
    stop(
      "A survival task must have exactly two target columns (time and event).",
      call. = FALSE
    )
  }
  
  pred_row_ids <- pred$row_ids
  
  if (is.null(pred_row_ids) ||
      length(pred_row_ids) != length(risk) ||
      anyNA(pred_row_ids) ||
      anyDuplicated(pred_row_ids) ||
      !all(pred_row_ids %in% task$row_ids)) {
    stop(
      "Prediction row IDs are missing, duplicated, or inconsistent with the risk scores.",
      call. = FALSE
    )
  }
  
  truth <- tryCatch(
    task$truth(rows = pred_row_ids),
    error = function(e) {
      stop(
        "Could not extract prediction-aligned survival outcomes using `task$truth()`: ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  
  # In mlr3proba, TaskSurv$truth() returns a survival response.
  # For right-censored tasks this is a two-column Surv matrix, not
  # necessarily a data.frame with target column names.
  truth_type <- attr(truth, "type", exact = TRUE)
  
  if (!identical(truth_type, "right")) {
    type_label <- if (is.null(truth_type)) "unknown" else as.character(truth_type)
    stop(
      paste0(
        "Only right-censored survival outcomes are supported; ",
        "the extracted Surv object has type '", type_label, "'."
      ),
      call. = FALSE
    )
  }
  
  truth_mat <- tryCatch(
    as.matrix(unclass(truth)),
    error = function(e) {
      stop(
        "Could not convert `task$truth()` to a survival outcome matrix: ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
  
  if (length(dim(truth_mat)) != 2L ||
      ncol(truth_mat) != 2L ||
      nrow(truth_mat) != length(risk)) {
    stop(
      paste0(
        "`task$truth()` must provide a two-column right-censored ",
        "outcome matrix with one row per prediction."
      ),
      call. = FALSE
    )
  }
  
  if (!is.numeric(truth_mat)) {
    stop(
      "The extracted survival time and event columns must be numeric.",
      call. = FALSE
    )
  }
  
  # TaskSurv stores the two outcome columns in target_names order.
  # Assigning names here makes the mapping explicit without relying on
  # as.data.frame(Surv), which may collapse the matrix into one column.
  colnames(truth_mat) <- target_names
  
  # Treat non-finite risk scores as missing; .validate_surv() then excludes
  # those observations together with incomplete outcomes.
  risk[!is.finite(risk)] <- NA_real_
  
  x <- .validate_surv(
    time = as.numeric(truth_mat[, 1L]),
    status = as.numeric(truth_mat[, 2L]),
    risk = risk
  )
  
  events_used <- sum(x$status == 1L)
  
  if (x$n_used < 2L || events_used < 1L) {
    warning(
      "Insufficient complete observations or events; returning NA estimates.",
      call. = FALSE
    )
    
    out_methods <- switch(
      method,
      harrell = "Harrell",
      uno = "Uno",
      both = c("Harrell", "Uno")
    )
    
    out <- do.call(
      rbind,
      lapply(out_methods, function(m) {
        .make_cindex_row(
          method = m,
          cindex = NA_real_,
          se = NA_real_,
          n_total = x$n_total,
          n_used = x$n_used,
          events_used = events_used,
          ci_method = ci_method
        )
      })
    )
    
    rownames(out) <- NULL
    return(out)
  }
  
  if (length(unique(x$risk)) < 2L) {
    warning(
      "Predicted risk scores have no variation; C-index estimates may be uninformative.",
      call. = FALSE
    )
  }
  
  # ------------------------------------------------------------------------
  # 4. Harrell's C-index
  # ------------------------------------------------------------------------
  
  rows <- list()
  
  if (method %in% c("harrell", "both")) {
    
    cc <- tryCatch(
      survival::concordance(
        survival::Surv(x$time, x$status) ~ x$risk,
        reverse = TRUE
      ),
      error = function(e) {
        warning(
          "Harrell's C-index calculation failed: ",
          conditionMessage(e),
          call. = FALSE
        )
        NULL
      }
    )
    
    if (is.null(cc)) {
      
      c_raw <- NA_real_
      se_raw <- NA_real_
      
    } else {
      
      c_raw <- as.numeric(cc$concordance)[1L]
      v_raw <- as.numeric(cc$var)[1L]
      
      se_raw <- if (
        length(v_raw) == 1L &&
        is.finite(v_raw) &&
        v_raw >= 0
      ) {
        sqrt(v_raw)
      } else {
        NA_real_
      }
      
      if (!is.finite(c_raw)) {
        c_raw <- NA_real_
      }
    }
    
    fl <- .apply_cindex_flip(
      c_raw,
      flip_below_0.5,
      "Harrell's C-index"
    )
    
    rows <- c(
      rows,
      list(
        .make_cindex_row(
          method = "Harrell",
          cindex = fl$cindex,
          se = se_raw,
          n_total = x$n_total,
          n_used = x$n_used,
          events_used = events_used,
          ci_method = ci_method
        )
      )
    )
  }
  
  # ------------------------------------------------------------------------
  # 5. Uno's C-index
  # ------------------------------------------------------------------------
  
  if (method %in% c("uno", "both")) {
    
    # ----------------------------------------------------------------------
    # 5A. survC1 pathway: point estimate + bootstrap SE
    # ----------------------------------------------------------------------
    
    if (isTRUE(use_survC1)) {
      
      if (!requireNamespace("survC1", quietly = TRUE)) {
        stop(
          "Package 'survC1' is required when `use_survC1 = TRUE`.",
          call. = FALSE
        )
      }
      
      tau_eff <- if (is.null(tau)) {
        0.9 * max(x$time[x$status == 1L])
      } else {
        tau
      }
      
      if (!is.finite(tau_eff) || tau_eff <= 0) {
        stop(
          "The effective `tau` for Uno's C-index must be positive and finite.",
          call. = FALSE
        )
      }
      
      .uno_c <- function(tm, st, rk, tw) {
        
        result <- survC1::Est.Cval(
          cbind(tm, st, rk),
          tw,
          nofit = TRUE
        )
        
        value <- as.numeric(result$Dhat)[1L]
        
        if (length(value) != 1L || !is.finite(value)) {
          return(NA_real_)
        }
        
        value
      }
      
      c_raw <- tryCatch(
        .uno_c(x$time, x$status, x$risk, tau_eff),
        error = function(e) {
          warning(
            "Uno's C-index calculation using survC1 failed: ",
            conditionMessage(e),
            call. = FALSE
          )
          NA_real_
        }
      )
      
      # Optional reproducibility: set the seed for the bootstrap only and
      # restore the caller's random number generator state on exit.
      if (!is.null(seed)) {
        old_seed <- if (exists(".Random.seed", envir = globalenv(),
                               inherits = FALSE)) {
          get(".Random.seed", envir = globalenv(), inherits = FALSE)
        } else {
          NULL
        }
        on.exit({
          if (is.null(old_seed)) {
            if (exists(".Random.seed", envir = globalenv(),
                       inherits = FALSE)) {
              rm(".Random.seed", envir = globalenv())
            }
          } else {
            assign(".Random.seed", old_seed, envir = globalenv())
          }
        }, add = TRUE)
        set.seed(seed)
      }
      
      # Bootstrap the evaluation observations while keeping the
      # fitted risk scores fixed.
      bs <- vapply(
        seq_len(itr),
        function(b) {
          
          idx <- sample.int(
            x$n_used,
            size = x$n_used,
            replace = TRUE
          )
          
          # Resamples without event information cannot be evaluated.
          if (sum(x$status[idx] == 1L) < 1L) {
            return(NA_real_)
          }
          
          tryCatch(
            .uno_c(
              x$time[idx],
              x$status[idx],
              x$risk[idx],
              tau_eff
            ),
            error = function(e) NA_real_
          )
        },
        numeric(1L)
      )
      
      valid_bs <- bs[is.finite(bs)]
      n_valid_boot <- length(valid_bs)
      min_valid_boot <- max(2L, ceiling(0.5 * itr))
      
      # Do not report a bootstrap SE when the point estimate failed or
      # when fewer than half of the requested replicates were estimable.
      if (!is.finite(c_raw) || n_valid_boot < min_valid_boot) {
        se_raw <- NA_real_
      } else {
        se_raw <- stats::sd(valid_bs)
        if (!is.finite(se_raw)) {
          se_raw <- NA_real_
        }
      }
      
      if (n_valid_boot < min_valid_boot) {
        warning(
          sprintf(
            paste0(
              "Only %d/%d valid Uno bootstrap replicates were obtained; ",
              "the bootstrap SE and confidence interval are reported as NA."
            ),
            n_valid_boot,
            itr
          ),
          call. = FALSE
        )
      }
      
      fl <- .apply_cindex_flip(
        c_raw,
        flip_below_0.5,
        "Uno's C-index"
      )
      
      rows <- c(
        rows,
        list(
          .make_cindex_row(
            method = "Uno",
            cindex = fl$cindex,
            se = se_raw,
            n_total = x$n_total,
            n_used = x$n_used,
            events_used = events_used,
            ci_method = ci_method
          )
        )
      )
      
      message(
        sprintf(
          "[Uno] survC1 estimate; valid bootstrap replicates: %d/%d.",
          n_valid_boot,
          itr
        )
      )
      
    } else {
      
      # --------------------------------------------------------------------
      # 5B. mlr3proba G2 pathway: requires original training task
      # --------------------------------------------------------------------
      
      if (is.null(train_object)) {
        stop(
          paste0(
            "Uno's C-index with weight_meth = 'G2' requires `train_object`.\n",
            "`train_object` must be the original TaskSurv or PrognosiX ",
            "used to train `learner`.\n",
            "The evaluation task in `object` cannot replace the training task.\n",
            "For apparent performance, pass the same object for both arguments."
          ),
          call. = FALSE
        )
      }
      
      train_task <- surv_extract_task(train_object)
      
      if (!inherits(train_task, "TaskSurv")) {
        stop(
          "`train_object` must resolve to a valid TaskSurv.",
          call. = FALSE
        )
      }
      
      if (train_task$nrow < 2L) {
        stop(
          "`train_object` must contain at least two training observations.",
          call. = FALSE
        )
      }
      
      train_ids <- train_task$row_ids
      
      if (length(train_ids) != train_task$nrow ||
          anyNA(train_ids)) {
        stop(
          "Invalid training row IDs in `train_object`.",
          call. = FALSE
        )
      }
      
      m <- mlr3::msr(
        "surv.cindex",
        weight_meth = "G2"
      )
      
      # A failure here must not discard an already computed Harrell row,
      # so it is reported as a warning and returned as NA (as in the
      # Harrell and survC1 pathways).
      c_raw <- tryCatch(
        {
          score_value <- as.numeric(
            pred$score(
              m,
              task = train_task,
              train_set = train_ids
            )
          )
          
          if (length(score_value) != 1L ||
              !is.finite(score_value)) {
            NA_real_
          } else {
            score_value
          }
        },
        error = function(e) {
          warning(
            paste0(
              "Uno's G2 C-index calculation failed. ",
              "Check that `train_object` is the original training task ",
              "used for this learner. Underlying error: ",
              conditionMessage(e)
            ),
            call. = FALSE
          )
          NA_real_
        }
      )
      
      fl <- .apply_cindex_flip(
        c_raw,
        flip_below_0.5,
        "Uno's G2 C-index"
      )
      
      rows <- c(
        rows,
        list(
          .make_cindex_row(
            method = "Uno",
            cindex = fl$cindex,
            se = NA_real_,
            n_total = x$n_total,
            n_used = x$n_used,
            events_used = events_used,
            ci_method = ci_method
          )
        )
      )
      
      message(
        paste0(
          "[Uno] G2-weighted point estimate calculated using ",
          "the original training task. Bootstrap SE/CI are not ",
          "provided by this pathway."
        )
      )
    }
  }
  
  # ------------------------------------------------------------------------
  # 6. Combine results
  # ------------------------------------------------------------------------
  
  out <- do.call(rbind, rows)
  
  rownames(out) <- NULL
  
  out
}


#' Benchmark survival learners with per-learner failure isolation
#'
#' Every learner is resampled on identical folds inside \code{tryCatch}; a failing learner
#' is reported in \code{$failed} and excluded, it no longer aborts the run.
#' @importFrom lgr get_logger
#' @param object \code{TaskSurv} or \code{PrognosiX}.
#' @param learners_list List of mlr3 learners; default \code{surv_default_learner_ids()}.
#' @param resampling Optional mlr3 resampling (instantiated on the task if needed).
#' @param palette Fill colours. \code{NULL} = \code{wesanderson} continuous
#'   (\code{"Zissou1"}); a single string naming a \code{wesanderson} palette = continuous
#'   interpolation; a colour vector or a function \code{f(n)} also accepted.
#' @param folds,repeats CV folds / repeats when \code{resampling} is NULL.
#' @param quiet Silence mlr3 INFO logging.
#' @return A list: \code{table} (learner_id, surv.cindex, cindex_sd, n_iter, median_cindex),
#'   \code{plot}, \code{failed}, \code{scores}, \code{bmr} (NULL; kept for compatibility).
#' @export
surv_run_algorithm_benchmark <- function(object,
                                         learners_list = NULL,
                                         resampling = NULL,
                                         palette = NULL,
                                         folds = 5,
                                         repeats = 1,
                                         quiet = TRUE) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  task <- surv_extract_task(object)
  
  if (is.null(learners_list)) {
    ids <- surv_default_learner_ids()
    if (length(ids) == 0L) stop("No usable learners found. Run surv_list_learners().", call. = FALSE)
    message("[Benchmark] Default learner set: ", paste(ids, collapse = ", "))
    learners_list <- lapply(ids, surv_get_learner, task = task)
  }
  
  # --- resampling + human-readable description ---------------------------------
  if (is.null(resampling)) {
    resampling <- if (repeats > 1) mlr3::rsmp("repeated_cv", folds = folds, repeats = repeats)
    else mlr3::rsmp("cv", folds = folds)
    cv_desc <- if (repeats > 1) sprintf("%d-fold CV \u00d7 %d repeats", folds, repeats)
    else sprintf("%d-fold CV", folds)
  } else {
    pv <- tryCatch(resampling$param_set$values, error = function(e) list())
    if (!is.null(pv$folds) && !is.null(pv$repeats)) {
      cv_desc <- sprintf("%d-fold CV \u00d7 %d repeats", pv$folds, pv$repeats)
    } else if (!is.null(pv$folds)) {
      cv_desc <- sprintf("%d-fold CV", pv$folds)
    } else {
      cv_desc <- resampling$id
    }
  }
  
  # Re-instantiate if the resampling was never used or was used on another task.
  if (!resampling$is_instantiated || !identical(resampling$task_hash, task$hash)) {
    resampling <- resampling$clone(deep = TRUE)
    resampling$instantiate(task)
  }
  
  if (quiet && requireNamespace("lgr", quietly = TRUE)) {
    lg <- lgr::get_logger("mlr3"); old_thr <- lg$threshold
    lg$set_threshold("warn"); on.exit(lg$set_threshold(old_thr), add = TRUE)
  }
  
  msr_c <- mlr3::msr("surv.cindex")
  ok_rows <- list(); fail_rows <- list(); score_rows <- list()
  
  for (l in learners_list) {
    lid <- l$id
    message(sprintf("[Benchmark] %s ...", lid), appendLF = FALSE)
    rr <- tryCatch(
      mlr3::resample(task, l$clone(deep = TRUE), resampling, store_models = FALSE),
      error = function(e) e)
    if (inherits(rr, "error")) {
      msg <- substr(gsub("\\s+", " ", conditionMessage(rr)), 1, 140)
      message(" FAILED: ", msg)
      fail_rows[[length(fail_rows) + 1L]] <- data.frame(learner_id = lid, reason = msg, stringsAsFactors = FALSE)
      next
    }
    sc <- as.numeric(rr$score(msr_c)[[msr_c$id]])
    if (all(is.na(sc))) {
      message(" FAILED: C-index is NA in every fold")
      fail_rows[[length(fail_rows) + 1L]] <- data.frame(learner_id = lid, reason = "C-index NA in every fold", stringsAsFactors = FALSE)
      next
    }
    message(sprintf(" C-index = %.3f", mean(sc, na.rm = TRUE)))
    ok_rows[[length(ok_rows) + 1L]] <- data.frame(
      learner_id = lid, surv.cindex = mean(sc, na.rm = TRUE),
      cindex_sd = stats::sd(sc, na.rm = TRUE), n_iter = sum(!is.na(sc)),
      stringsAsFactors = FALSE)
    score_rows[[length(score_rows) + 1L]] <- data.frame(learner_id = lid, cindex = sc, stringsAsFactors = FALSE)
  }
  
  failed <- if (length(fail_rows)) do.call(rbind, fail_rows) else
    data.frame(learner_id = character(0), reason = character(0))
  if (length(ok_rows) == 0L) {
    stop("All learners failed:\n", paste(sprintf("  %s: %s", failed$learner_id, failed$reason), collapse = "\n"),
         call. = FALSE)
  }
  if (nrow(failed)) {
    warning("Learners that failed and were excluded: ", paste(failed$learner_id, collapse = ", "),
            call. = FALSE)
  }
  
  # --- sort table and scores by MEDIAN C-index --------------------------------
  tab    <- do.call(rbind, ok_rows)
  scores <- do.call(rbind, score_rows)
  med    <- tapply(scores$cindex, scores$learner_id, stats::median, na.rm = TRUE)
  tab$median_cindex <- as.numeric(med[tab$learner_id])
  tab <- tab[order(-tab$median_cindex), , drop = FALSE]
  rownames(tab) <- NULL
  scores$learner_id <- factor(scores$learner_id, levels = rev(tab$learner_id))
  
  # --- fill colours: continuous wesanderson by default ------------------------
  n_l <- nlevels(scores$learner_id)
  cols <- local({
    if (is.function(palette)) return(palette(n_l))
    if (is.null(palette)) {
      if (requireNamespace("wesanderson", quietly = TRUE)) {
        return(wesanderson::wes_palette("Zissou1", n_l, type = "continuous"))
      }
      return(grDevices::hcl.colors(n_l, "viridis"))
    }
    if (is.character(palette) && length(palette) == 1L) {
      if (requireNamespace("wesanderson", quietly = TRUE) &&
          palette %in% names(wesanderson::wes_palettes)) {
        return(wesanderson::wes_palette(palette, n_l, type = "continuous"))
      }
      if (requireNamespace("wesanderson", quietly = TRUE)) {
        warning(sprintf("'%s' is not a wesanderson palette, treating as colour", palette),
                call. = FALSE)
      }
    }
    if (length(palette) >= n_l) return(palette[seq_len(n_l)])
    grDevices::colorRampPalette(palette)(n_l)
  })
  
  # --- plot -------------------------------------------------------------------
  theme_fn <- if (requireNamespace("ggprism", quietly = TRUE)) ggprism::theme_prism else ggplot2::theme_bw
  p <- ggplot2::ggplot(scores, ggplot2::aes(x = learner_id, y = cindex, fill = learner_id)) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.15, size = 1.5, alpha = 0.8) +
    ggplot2::scale_fill_manual(values = stats::setNames(cols, levels(scores$learner_id))) +
    ggplot2::coord_flip() +
    ggplot2::labs(title = "Algorithm Performance Comparison",
                  subtitle = sprintf("%s C-index (sorted by median; dashed = 0.5, no discrimination)",
                                     cv_desc),
                  x = NULL, y = "C-Index") +
    theme_fn() + ggplot2::theme(legend.position = "none")
  print(p)
  
  list(bmr = NULL, table = tab, plot = p, failed = failed, scores = scores)
}