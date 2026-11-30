# =============================================================================
# icare Package Module 4: Advanced Extensions for PrognosiX (Full Suite)
# =============================================================================
# Greenwood-based KM estimate of S(t0). Returns NA if status at t0 is unknown
# (i.e. the longest follow-up is a censoring before t0).
.km_at <- function(time, status, t0) {
  na <- c(surv = NA_real_, se = NA_real_)
  if (length(time) < 2L) return(na)
  tmax <- max(time)
  if (tmax < t0 && all(status[time == tmax] == 0)) return(na)
  fit <- survival::survfit(survival::Surv(time, status) ~ 1)
  i <- findInterval(t0, fit$time)
  if (i == 0L) return(c(surv = 1, se = 0))
  c(surv = fit$surv[i], se = fit$surv[i] * fit$std.err[i])
}
# Output dir: honours set_output_root(); otherwise falls back to tempdir().
.ext_out_dir <- function(sub) get_output_dir("m4", sub)

# `blocks` is "required" for these two learners but can be filled automatically.
.surv_block_learners <- c("surv.priority_lasso", "surv.blockforest")

# Do not report `blocks` as a manual parameter any more.
if (!exists(".surv_probe_learner_orig", inherits = FALSE)) {
  .surv_probe_learner_orig <- .surv_probe_learner
}
.surv_probe_learner <- function(id) {
  pr <- .surv_probe_learner_orig(id)
  if (id %in% .surv_block_learners) {
    pr$required_params <- setdiff(pr$required_params, "blocks")
  }
  pr
}

# Number of design-matrix columns the learner will see (factors -> k-1 dummies)
.n_design_cols <- function(task) {
  d <- as.data.frame(task$data(cols = task$feature_names))
  sum(vapply(d, function(x) {
    if (is.factor(x) || is.character(x)) max(nlevels(factor(x)) - 1L, 1L) else 1L
  }, integer(1)))
}

.auto_blocks <- function(learner_id, task) {
  p <- .n_design_cols(task)
  if (identical(learner_id, "surv.priority_lasso")) {
    # one block = ordinary CV-lasso; real priorities need domain knowledge
    return(list(block1 = seq_len(p)))
  }
  if (identical(learner_id, "surv.blockforest")) {
    if (p < 2L) stop("surv.blockforest needs at least 2 features.", call. = FALSE)
    h <- ceiling(p / 2)
    return(list(block1 = seq_len(h), block2 = seq(h + 1L, p)))
  }
  NULL
}

#' Smoke-test every learner (train + predict on simulated data)
#'
#' Unlike surv_list_learners(), this catches RUNTIME failures such as
#' "'xgb.params' is not an exported object from 'namespace:xgboost'".
#' @param ids Learner ids (default: whole registry).
#' @return data.frame: id, status ("OK"/"FAILED"), c_index, problem, hint.
#' @export
surv_check_learners <- function(ids = NULL, n = 200, seed = 1) {
  reg <- .surv_learner_registry()
  ids <- ids %||% reg$id
  set.seed(seed)
  p <- 6
  X <- matrix(stats::rnorm(n * p), n, p, dimnames = list(NULL, paste0("V", 1:p)))
  lp <- 0.6 * X[, 1] - 0.5 * X[, 2]
  tt <- stats::rexp(n, exp(lp) / 20)
  cc <- stats::rexp(n, 1 / 40)
  d <- data.frame(X, time = pmax(pmin(tt, cc), 0.01), status = as.integer(tt <= cc))
  task <- surv_create_surv_task(d, "time", "status", id = "smoke")
  tr <- seq_len(round(n * 0.75)); te <- setdiff(seq_len(n), tr)
  
  hint_for <- function(msg) {
    if (grepl("xgb.params", msg, fixed = TRUE))
      return("xgboost too old for installed mlr3extralearners/mlr3learners: install.packages('xgboost') (>= 3.1), restart R")
    if (grepl("torch", msg, ignore.case = TRUE))
      return("torch::install_torch()")
    if (grepl("not registered", msg)) return("library(mlr3extralearners)")
    if (grepl("needs package", msg)) return("mlr3extralearners::install_learners(<id>)")
    ""
  }
  
  rows <- lapply(ids, function(id) {
    res <- tryCatch({
      l <- surv_get_learner(id, task)
      suppressWarnings(suppressMessages({
        l$train(task, row_ids = tr)
        pr <- l$predict(task, row_ids = te)
        ci <- as.numeric(pr$score(mlr3::msr("surv.cindex")))
      }))
      list(ok = TRUE, ci = ci, msg = "")
    }, error = function(e) {
      list(ok = FALSE, ci = NA_real_,
           msg = substr(gsub("\\s+", " ", conditionMessage(e)), 1, 200))
    })
    data.frame(id = id, status = if (res$ok) "OK" else "FAILED",
               c_index = res$ci, problem = res$msg, hint = hint_for(res$msg),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  print(out[, c("id", "status", "c_index", "problem")], row.names = FALSE)
  invisible(out)
}

#' Install what is missing so that all learners can run
#' @param ids Learner ids (default: whole registry).
#' @param update_xgboost Reinstall xgboost when it lacks xgb.params().
#' @export
surv_install_missing <- function(ids = NULL, update_xgboost = TRUE) {
  if (!requireNamespace("mlr3extralearners", quietly = TRUE))
    stop("Install mlr3extralearners first (r-universe: https://mlr-org.r-universe.dev).")
  lst <- surv_list_learners(ids = ids)
  miss <- lst$id[lst$status == "NOT_INSTALLED"]
  if (length(miss)) {
    message("[Install] ", paste(miss, collapse = ", "))
    for (m in miss) tryCatch(mlr3extralearners::install_learners(m),
                             error = function(e) message("  ! ", m, ": ", conditionMessage(e)))
  }
  if (update_xgboost && requireNamespace("xgboost", quietly = TRUE) &&
      !("xgb.params" %in% getNamespaceExports("xgboost"))) {
    message("[Install] xgboost ", as.character(utils::packageVersion("xgboost")),
            " has no xgb.params(); updating. RESTART R afterwards.")
    utils::install.packages("xgboost")
  }
  if (requireNamespace("torch", quietly = TRUE) && !torch::torch_is_installed()) {
    message("[Install] torch backend missing -> torch::install_torch()")
    torch::install_torch()
  }
  message("Done. Restart R, then run surv_check_learners().")
  invisible(NULL)
}


# cumulative/dynamic AUC at fixed times; timeROC if present, else risksetROC
.auc_at_times <- function(marker, time, status, times) {
  times <- times[times < max(time)]
  if (requireNamespace("timeROC", quietly = TRUE)) {
    fit <- timeROC::timeROC(T = time, delta = status, marker = marker, cause = 1,
                            weighting = "marginal", times = times, iid = FALSE)
    return(stats::setNames(as.numeric(fit$AUC), times))
  }
  vapply(times, function(t) {
    r <- tryCatch(risksetROC::CoxWeights(marker = marker, Stime = time, status = status,
                                         predict.time = t), error = function(e) NULL)
    if (is.null(r)) NA_real_ else r$AUC
  }, numeric(1))
}



#' Risk-Ordered Heatmap of Selected Features
#'
#' Draws the standard three-part prognostic figure: (1) the model risk score of
#' every sample, sorted from low to high and coloured by risk group, (2) the
#' observed outcome (event / censored) in the same order, and (3) a heatmap of
#' the feature-wise Z-scores of the selected features. If a feature carries
#' prognostic information, its colour changes systematically from the low-risk
#' end to the high-risk end.
#'
#' Z-scores are computed within the supplied data set (each feature is centred
#' and scaled across the plotted samples) and clipped at \code{clip_z}, so
#' colours are only comparable across samples within one figure. Samples are
#' ordered by the risk score only; the outcome strip is shown for reference
#' and is never used for ordering. Features with zero variance are set to 0.
#'
#' @param object A \code{TaskSurv} (e.g. a training or validation task) or a
#'   \code{PrognosiX} object (whole cohort).
#' @param learner A trained survival learner that supports \code{"crank"}
#'   predictions (higher = higher risk). Default \code{NULL}: the best model
#'   stored in \code{prog@best.model$learner}.
#' @param prog A \code{PrognosiX} object whose \code{@best.model} supplies the
#'   defaults for \code{learner}, \code{selected_features} and \code{cutoff}.
#'   If \code{NULL} and \code{object} is a \code{PrognosiX}, \code{object}
#'   itself is used.
#' @param selected_features Character vector of numeric features to display.
#'   Default \code{NULL}: \code{prog@best.model$features}, otherwise all
#'   features of the task.
#' @param cutoff Numeric risk-score threshold separating Low and High risk.
#'   Default \code{NULL}: \code{prog@best.model$cutoff} (estimated on the
#'   training set), otherwise the median risk score of \code{object}.
#' @param cluster_features Logical; hierarchically cluster features when at
#'   least three are shown (default \code{TRUE}).
#' @param clip_z Positive number; Z-scores are clipped to
#'   \code{[-clip_z, clip_z]} (default \code{2.5}).
#' @param title Plot title.
#' @param palette_name Name of any \pkg{RColorBrewer} palette (see
#'   \code{RColorBrewer::brewer.pal.info}); default \code{"Set3"}. Fixed
#'   positions are used: 1st = Low risk, 4th = High risk and high Z-score,
#'   5th = low Z-score, 6th = Event, 9th = Censored (recycled for short
#'   palettes). The Z-score midpoint is white.
#' @param save_plot Logical; save the figure as a PDF (default \code{FALSE}).
#' @param save_dir Directory used when \code{save_plot = TRUE}.
#' @param file_name Output PDF file name.
#' @param width PDF width in inches (default \code{10}).
#' @param height Optional PDF height in inches. If \code{NULL}, it is scaled
#'   with the number of features.
#'
#' @return A list with \code{plot} (patchwork object), \code{z_matrix}
#'   (features x samples, in plotted order), \code{risk_score} (sorted) and
#'   \code{cutoff}.
#'
#' @examples
#' \dontrun{
#' # Best model, features and cutoff all come from prog@best.model
#' res <- surv_plot_optimal_features_heatmap(val_task, prog = prog)
#' print(res$plot)
#' }
#'
#' @importFrom rlang .data
#' @export
surv_plot_features_heatmap <- function(
    object,
    learner = NULL,
    prog = NULL,
    selected_features = NULL,
    cutoff = NULL,
    cluster_features = TRUE,
    clip_z = 2.5,
    title = "Risk-Ordered Feature Heatmap",
    palette_name = "Set3",
    save_plot = FALSE,
    save_dir = sub_dir("05_discrimination"),
    file_name = "risk_ordered_feature_heatmap.pdf",
    width = 10,
    height = NULL
) {
  if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
    stop("Package 'RColorBrewer' is required.", call. = FALSE)
  }
  if (!palette_name %in% rownames(RColorBrewer::brewer.pal.info)) {
    stop("Unknown palette_name: see RColorBrewer::brewer.pal.info.", call. = FALSE)
  }
  
  # ---- 1. Defaults from the best model, data, risk score and sample order ----
  if (is.null(prog) && inherits(object, "PrognosiX")) prog <- object
  best <- if (!is.null(prog)) prog@best.model
  
  if (is.null(learner))           learner <- best$learner
  if (is.null(selected_features)) selected_features <- best$features
  if (is.null(cutoff))            cutoff <- best$cutoff
  if (is.null(learner)) {
    stop("Provide 'learner', or a 'prog' whose @best.model is set.", call. = FALSE)
  }
  
  task  <- surv_extract_task(object)
  df    <- as.data.frame(task$data())
  event <- as.integer(df[[task$target_names[2L]]]) == 1L
  
  if (is.null(selected_features)) selected_features <- task$feature_names
  x <- df[, selected_features, drop = FALSE]
  if (!all(vapply(x, is.numeric, logical(1L)))) {
    stop("All 'selected_features' must be numeric.", call. = FALSE)
  }
  
  risk <- as.numeric(learner$predict(task)$crank)
  if (is.null(cutoff)) cutoff <- stats::median(risk)
  ord <- order(risk)
  n   <- length(ord)
  idx <- seq_len(n)
  
  group  <- factor(ifelse(risk[ord] >= cutoff, "High risk", "Low risk"),
                   levels = c("Low risk", "High risk"))
  status <- factor(ifelse(event[ord], "Event", "Censored"),
                   levels = c("Censored", "Event"))
  
  # ---- 2. Feature-wise Z-score, clipped, features optionally clustered ----
  z <- scale(as.matrix(x))[ord, , drop = FALSE]
  z[!is.finite(z)] <- 0
  z <- pmax(pmin(z, clip_z), -clip_z)
  
  feat_order <- colnames(z)
  if (isTRUE(cluster_features) && ncol(z) >= 3L) {
    feat_order <- feat_order[stats::hclust(stats::dist(t(z)), "complete")$order]
  }
  
  # ---- 3. Colours (fixed ColorBrewer positions) ----
  pal  <- RColorBrewer::brewer.pal(
    RColorBrewer::brewer.pal.info[palette_name, "maxcolors"], palette_name
  )
  pick <- function(i) pal[(i - 1L) %% length(pal) + 1L]
  cols <- c("Low risk" = pick(1L), "High risk" = pick(4L),
            "Censored" = pick(9L), "Event" = pick(6L))
  
  # ---- 4. Panels (all share the same numeric x axis) ----
  no_x <- ggplot2::theme(
    axis.text.x = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_blank()
  )
  
  p_risk <- ggplot2::ggplot(
    data.frame(x = idx, risk = risk[ord], group = group),
    ggplot2::aes(x = .data$x, y = .data$risk, fill = .data$group)
  ) +
    ggplot2::geom_col(width = 1) +
    ggplot2::geom_hline(yintercept = cutoff, linetype = "dashed") +
    ggplot2::scale_fill_manual(values = cols[c("Low risk", "High risk")],
                               name = "Risk group") +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = "Risk score") +
    ggplot2::theme_classic(base_size = 11) +
    no_x +
    ggplot2::theme(legend.position = "top")
  
  p_out <- ggplot2::ggplot(
    data.frame(x = idx, y = "Outcome", status = status),
    ggplot2::aes(x = .data$x, y = .data$y, fill = .data$status)
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_manual(values = cols[c("Censored", "Event")], name = NULL) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 9, face = "bold",
                                          margin = ggplot2::margin(r = 4)),
      legend.position = "top"
    )
  
  z_long <- expand.grid(x = idx, Feature = feat_order, KEEP.OUT.ATTRS = FALSE,
                        stringsAsFactors = FALSE)
  z_long$Zscore  <- as.vector(z[, feat_order, drop = FALSE])
  z_long$Feature <- factor(z_long$Feature, levels = rev(feat_order))
  
  p_heat <- ggplot2::ggplot(
    z_long,
    ggplot2::aes(x = .data$x, y = .data$Feature, fill = .data$Zscore)
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(
      low = pick(5L), mid = "#FFFFFF", high = pick(4L),
      midpoint = 0, limits = c(-clip_z, clip_z), name = "Z-score"
    ) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(
      x = sprintf("Samples (n = %d, ordered by risk score)", n), y = NULL
    ) +
    ggprism::theme_prism(base_size = 11) +
    no_x +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 9),
                   legend.position = "bottom")
  
  # ---- 5. Combine ----
  p <- p_risk / p_out / p_heat +
    patchwork::plot_layout(heights = c(0.5, 0.06, 1)) +
    patchwork::plot_annotation(
      title = title,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 13)
      )
    )
  
  # ---- 6. Save ----
  if (isTRUE(save_plot)) {
    dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
    ggplot2::ggsave(
      filename = file.path(save_dir, file_name), plot = p,
      device = grDevices::cairo_pdf, width = width,
      height = if (is.null(height)) max(5, length(feat_order) * 0.35 + 3) else height,
      units = "in"
    )
  }
  
  list(plot = p, z_matrix = t(z[, feat_order, drop = FALSE]),
       risk_score = risk[ord], cutoff = cutoff)
}

#' Apply Training Cutoff to Validation Cohort and Save KM Plot
#'
#' Extracts risk-group cutoffs from a training Kaplan-Meier stratification
#' object (typically produced by \code{\link{surv_plot_risk_km}}), applies them
#' to a validation survival task or \code{PrognosiX} object, saves the resulting
#' Kaplan-Meier plot as a PDF, and returns the validation \code{ggsurvplot}
#' object.
#'
#' @param km_train A \code{ggsurvplot} object returned by
#'   \code{\link{surv_plot_risk_km}} on the training set, containing cutoffs
#'   accessible via \code{\link{get_cf}}.
#' @param label Character string naming the model or cohort label (used for
#'   console messages and the output filename \code{km_val_<tolower(label)>.pdf}).
#' @param learner A trained \code{mlr3} survival learner supporting
#'   \code{"crank"} predictions. Defaults to \code{best_lrn} if available in
#'   the calling/search environment.
#' @param object A \code{TaskSurv} or \code{PrognosiX} object representing the
#'   validation dataset. Defaults to \code{val_task} if available in the
#'   calling/search environment.
#' @param risk_table Logical; whether to display the risk table below the
#'   Kaplan-Meier curves. Default is \code{FALSE}.
#' @param fallback Numeric vector of fallback cutoffs used when
#'   \code{get_cf(km_train)} returns \code{NULL} or empty/non-finite values.
#'   Defaults to \code{opt_cutoff} if available.
#' @param save_plot Logical; whether to save the plot to disk. Default is
#'   \code{TRUE}.
#' @param save_dir Character; output directory path. When \code{NULL}, uses
#'   \code{sub_dir("03_evaluation")} if available, otherwise \code{getwd()}.
#' @param width Numeric; plot width in inches. Default is \code{8}.
#' @param height Numeric; plot height in inches. Default is \code{6}.
#'
#' @return A \code{ggsurvplot} object from applying the cutoffs to the
#'   validation dataset (with cutoffs stored as an attribute).
#'
#' @examples
#' \dontrun{
#' veteran <- survival::veteran
#' set.seed(42)
#' idx <- sample(seq_len(nrow(veteran)), size = floor(0.7 * nrow(veteran)))
#' train_task <- surv_create_surv_task(veteran[idx, ], time_col = "time", event_col = "status")
#' val_task   <- surv_create_surv_task(veteran[-idx, ], time_col = "time", event_col = "status")
#'
#' lrn <- surv_get_learner("surv.coxph", train_task)
#' lrn$train(train_task)
#'
#' km_train <- surv_plot_risk_km(lrn, train_task, cutoff_method = "median")
#' km_val <- surv_apply_cutoff_to_val(
#'   km_train   = km_train,
#'   label      = "CoxPH",
#'   learner    = lrn,
#'   object     = val_task,
#'   risk_table = TRUE,
#'   save_plot  = FALSE
#' )
#' print(km_val)
#' }
#'
#' @seealso \code{\link{surv_plot_risk_km}}, \code{\link{get_cf}}
#' @export
surv_apply_cutoff_to_val <- function(
    km_train,
    label,
    learner = get0("best_lrn", envir = parent.frame(), inherits = TRUE),
    object = get0("val_task", envir = parent.frame(), inherits = TRUE),
    risk_table = FALSE,
    fallback = get0("opt_cutoff", envir = parent.frame(), inherits = TRUE),
    save_plot = TRUE,
    save_dir = NULL,
    width = 8,
    height = 6
) {
  # ---- 1. Input validation ----
  if (missing(km_train) || is.null(km_train)) {
    stop("'km_train' must be supplied.", call. = FALSE)
  }
  
  if (!is.character(label) || length(label) != 1L ||
      is.na(label) || !nzchar(trimws(label))) {
    stop("'label' must be a non-empty character string.", call. = FALSE)
  }
  label <- trimws(label)
  
  if (is.null(learner) || !is.function(learner$predict)) {
    stop("'learner' must be a trained learner with a predict() method.",
         call. = FALSE)
  }
  
  if (is.null(object)) {
    stop("'object' (validation TaskSurv or PrognosiX) must be supplied.",
         call. = FALSE)
  }
  
  if (!is.logical(risk_table) || length(risk_table) != 1L || is.na(risk_table)) {
    stop("'risk_table' must be TRUE or FALSE.", call. = FALSE)
  }
  
  if (!is.logical(save_plot) || length(save_plot) != 1L || is.na(save_plot)) {
    stop("'save_plot' must be TRUE or FALSE.", call. = FALSE)
  }
  
  if (!is.numeric(width) || length(width) != 1L || !is.finite(width) || width <= 0 ||
      !is.numeric(height) || length(height) != 1L || !is.finite(height) || height <= 0) {
    stop("'width' and 'height' must be positive finite numbers.", call. = FALSE)
  }
  
  # ---- 2. Extract and validate cutoffs ----
  cf <- get_cf(km_train)
  if (is.null(cf) || length(cf) == 0L || all(!is.finite(suppressWarnings(as.numeric(cf))))) {
    if (is.null(fallback) || length(fallback) == 0L ||
        all(!is.finite(suppressWarnings(as.numeric(fallback))))) {
      stop(
        sprintf("'%s': get_cf() returned no valid cutoffs and no valid fallback is available.",
                label),
        call. = FALSE
      )
    }
    warning(
      sprintf("%s: get_cf() returned NULL/empty, falling back to supplied fallback cutoff(s).",
              label),
      call. = FALSE
    )
    cf <- fallback
  }
  cf_num <- suppressWarnings(as.numeric(cf))
  if (all(is.finite(cf_num))) {
    cf <- cf_num
  }
  
  cat(sprintf(
    "%-12s cutoff(s) applied to validation: %s\n",
    label,
    if (is.numeric(cf)) paste(round(cf, 4), collapse = ", ") else paste(as.character(cf), collapse = ", ")
  ))
  
  # ---- 3. Generate validation KM plot ----
  km_val <- surv_plot_risk_km(
    learner        = learner,
    object         = object,
    cutoff_method  = "custom",
    custom_cutoffs = cf,
    risk_table     = risk_table
  )
  
  # ---- 4. Save PDF if requested ----
  if (isTRUE(save_plot)) {
    if (is.null(save_dir)) {
      save_dir <- if (exists("sub_dir", mode = "function")) {
        sub_dir("03_evaluation")
      } else {
        getwd()
      }
    }
    
    if (!is.character(save_dir) || length(save_dir) != 1L ||
        is.na(save_dir) || !nzchar(save_dir)) {
      stop("'save_dir' must be a non-empty directory path.", call. = FALSE)
    }
    
    if (!dir.exists(save_dir)) {
      dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)
    }
    
    out_file <- file.path(save_dir, paste0("km_val_", tolower(label), ".pdf"))
    plot_obj <- if (is.list(km_val) && !is.null(km_val$plot)) km_val$plot else km_val
    
    ggplot2::ggsave(
      filename = out_file,
      plot     = plot_obj,
      width    = width,
      height   = height
    )
  }
  
  km_val
}

# ---------------------------------------------------------------------------
#  Competing Risks: Fine-Gray or Cause-Specific Cox (Robust)
# ---------------------------------------------------------------------------
#' Run a Cause-Specific Competing Risks Survival Model
#'
#' Fits a cause-specific survival model for a target event code (`cause`),
#' treating competing events as censored observations. Results reflect
#' cause-specific hazards rather than subdistribution hazards.
#'
#' @param object A `PrognosiX`, `TaskSurv`, or `data.frame`.
#' @param cause Event code for the event of interest (default 1).
#' @param learner_id Survival learner ID passed to `surv_get_learner()` /
#'   `surv_train_and_tune()` (default `"surv.coxph"`).
#' @param time_col Survival time column name (required when `object` is a `data.frame`).
#' @param status_col Event status column name (required when `object` is a `data.frame`).
#' @param min_events Minimum required events for `cause` (default 10).
#' @param ... Additional arguments passed to `surv_train_and_tune()`.
#'
#' @return A list containing `learner`, `cv_cindex`, `model_type`,
#'   `cause`, `n_events`, and `n_competing`.
#' @export
run_competing_risks <- function(object,
                                cause = 1,
                                learner_id = "surv.coxph",
                                time_col = NULL,
                                status_col = NULL,
                                min_events = 10,
                                ...) {
  if (!requireNamespace("mlr3proba", quietly = TRUE)) {
    stop("Package 'mlr3proba' is required.", call. = FALSE)
  }
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required.", call. = FALSE)
  }
  
  if (inherits(object, "PrognosiX")) {
    task <- surv_extract_task(object)
    df <- as.data.frame(task$data())
    time_col <- task$target_names[1]
    status_col <- task$target_names[2]
  } else if (inherits(object, "TaskSurv")) {
    df <- as.data.frame(object$data())
    time_col <- object$target_names[1]
    status_col <- object$target_names[2]
  } else if (is.data.frame(object)) {
    stopifnot(!is.null(time_col), !is.null(status_col),
              all(c(time_col, status_col) %in% names(object)))
    df <- object
  } else {
    stop("`object` must be a PrognosiX, TaskSurv, or data.frame.", call. = FALSE)
  }
  
  st <- df[[status_col]]
  n_events <- sum(st == cause, na.rm = TRUE)
  if (n_events < min_events) {
    stop(sprintf("Only %d events for cause %s (need >= %d).",
                 n_events, as.character(cause), min_events), call. = FALSE)
  }
  n_competing <- sum(!is.na(st) & !(st %in% c(0, cause)))
  
  # Cause-specific coding: target cause -> 1, competing events & 0 -> 0
  df[[status_col]] <- as.integer(!is.na(st) & st == cause)
  
  # Drop constant columns before building TaskSurv
  non_target <- setdiff(names(df), c(time_col, status_col))
  keep_feats <- non_target[vapply(df[non_target], function(x) {
    length(unique(x[!is.na(x)])) >= 2L
  }, logical(1))]
  dropped_feats <- setdiff(non_target, keep_feats)
  if (length(dropped_feats) > 0L) {
    warning("Removing constant features: ", paste(dropped_feats, collapse = ", "), call. = FALSE)
  }
  
  df_clean <- df[, c(time_col, status_col, keep_feats), drop = FALSE]
  task <- surv_create_surv_task(df_clean, time_col, status_col)
  tune_res <- surv_train_and_tune(object = task, learner_id = learner_id, ...)
  
  list(
    learner = tune_res$learner,
    cv_cindex = tune_res$cv_performance,
    model_type = "cause-specific",
    cause = cause,
    n_events = n_events,
    n_competing = n_competing
  )
}

#' Run a Fine-Gray Subdistribution Hazard Competing Risks Model
#'
#' Fits a Fine-Gray competing risks model for a target event code (`cause`)
#' using `survival::finegray()` to build the weighted subdistribution risk set,
#' followed by `survival::coxph()` with cluster/robust variance estimation.
#' Results correspond to subdistribution hazards and cumulative incidence
#' functions (CIF), distinct from cause-specific hazards in `run_competing_risks()`.
#'
#' @param object A `PrognosiX`, `TaskSurv`, or `data.frame`.
#' @param cause Event code for the primary event of interest (default `1`).
#' @param competing_codes Optional vector of event codes treated as competing
#'   events. If `NULL` (default), all non-`NA` values other than `0` and
#'   `cause` are treated as competing events.
#' @param censor_code Event code representing censoring (default `0`).
#' @param features Optional character vector of predictor column names. If
#'   `NULL`, uses all non-target columns.
#' @param time_col Survival/follow-up time column name (required when
#'   `object` is a `data.frame`).
#' @param status_col Competing-risk status column name (required when
#'   `object` is a `data.frame`).
#' @param min_events Minimum number of primary events (`cause`) required
#'   (default `10`).
#'
#' @return A list containing `model` (`coxph` fit), `fg_data` (`fgdata` object),
#'   `model_type` (`"finegray"`), `cause`, `n_events`, `n_competing`,
#'   `n_censored`, and `features`.
#' @export
run_finegray_cr <- function(object,
                            cause = 1,
                            competing_codes = NULL,
                            censor_code = 0,
                            features = NULL,
                            time_col = NULL,
                            status_col = NULL,
                            min_events = 10) {

  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required. Install with: install.packages('survival')",
         call. = FALSE)
  }
  
  if (inherits(object, "PrognosiX")) {
    task <- surv_extract_task(object)
    df <- as.data.frame(task$data())
    time_col <- task$target_names[1L]
    status_col <- task$target_names[2L]
    if (is.null(features)) features <- task$feature_names
  } else if (inherits(object, "TaskSurv")) {
    df <- as.data.frame(object$data())
    time_col <- object$target_names[1L]
    status_col <- object$target_names[2L]
    if (is.null(features)) features <- object$feature_names
  } else if (is.data.frame(object)) {
    stopifnot(!is.null(time_col), !is.null(status_col),
              all(c(time_col, status_col) %in% names(object)))
    df <- object
    if (is.null(features)) features <- setdiff(names(df), c(time_col, status_col))
  } else {
    stop("`object` must be a PrognosiX, TaskSurv, or data.frame.", call. = FALSE)
  }
  
  features <- intersect(unique(as.character(features)), names(df))
  if (length(features) == 0L) {
    stop("No valid predictor columns found for Fine-Gray model.", call. = FALSE)
  }
  
  # Filter valid time and status rows
  keep_row <- !is.na(df[[time_col]]) & is.finite(df[[time_col]]) &
    df[[time_col]] > 0 & !is.na(df[[status_col]])
  df <- df[keep_row, , drop = FALSE]
  
  st <- df[[status_col]]
  if (is.null(competing_codes)) {
    competing_codes <- setdiff(unique(st), c(censor_code, cause))
  }
  
  n_events    <- sum(st == cause)
  n_competing <- sum(st %in% competing_codes)
  n_censored  <- sum(st == censor_code)
  
  if (n_events < min_events) {
    stop(sprintf("Only %d events for cause %s (need >= %d).",
                 n_events, as.character(cause), min_events), call. = FALSE)
  }
  
  # Drop constant predictors
  keep_feats <- features[vapply(df[features], function(x) {
    length(unique(x[!is.na(x)])) >= 2L
  }, logical(1))]
  dropped_feats <- setdiff(features, keep_feats)
  if (length(dropped_feats) > 0L) {
    warning("Removing constant features before Fine-Gray fit: ",
            paste(dropped_feats, collapse = ", "), call. = FALSE)
  }
  if (length(keep_feats) == 0L) {
    stop("All candidate features are constant; cannot fit Fine-Gray model.", call. = FALSE)
  }
  
  status_factor <- factor(
    ifelse(st == cause, "event_primary",
           ifelse(st %in% competing_codes, "event_competing", "censored")),
    levels = c("censored", "event_primary", "event_competing")
  )
  
  rhs <- paste(sprintf("`%s`", keep_feats), collapse = " + ")
  fg_formula <- stats::as.formula(
    sprintf("survival::Surv(`%s`, status_factor) ~ %s", time_col, rhs))
  
  work_df <- df[, c(time_col, keep_feats), drop = FALSE]
  work_df$status_factor <- status_factor
  work_df <- work_df[stats::complete.cases(work_df), , drop = FALSE]
  work_df$subject_id <- seq_len(nrow(work_df))
  
  fg_fit_data <- survival::finegray(
    formula = fg_formula, data = work_df, etype = "event_primary", id = subject_id)
  # survival 3.8.6 finegray() no longer returns an id column.

  
  cox_fg <- survival::coxph(
    stats::as.formula(sprintf("survival::Surv(fgstart, fgstop, fgstatus) ~ %s", rhs)),
    data = fg_fit_data, weights = fgwt)
  
  list(model = cox_fg, fg_data = fg_fit_data,
       cr_data = work_df, time_col = time_col,    
       model_type = "finegray", cause = cause,
       n_events = as.integer(n_events), n_competing = as.integer(n_competing),
       n_censored = as.integer(n_censored), features = keep_feats)
}

#' Plot Hazard Ratio Forest for Cause-Specific Competing Risks Model
#'
#' @param cr_res Result list returned by `run_competing_risks()`.
#' @param title Plot title.
#' @param save_plot Logical; whether to save as PDF (default `FALSE`).
#' @param save_dir Output directory when `save_plot = TRUE`.
#' @param file_name Output PDF file name.
#' @param width PDF width in inches (default `8`).
#' @param height Optional PDF height in inches.
#'
#' @return A `ggplot` object.
#' @export
surv_plot_cr_forest <- function(cr_res,
                                title = "Cause-Specific Hazard Ratio Forest",
                                save_plot = FALSE,
                                save_dir = sub_dir("08_advanced"),
                                file_name = "cr_cause_specific_forest.pdf",
                                width = 8,
                                height = NULL) {
  if (is.null(cr_res$learner) || is.null(cr_res$learner$model)) {
    stop("`cr_res$learner$model` is not available for forest plotting.", call. = FALSE)
  }
  
  fit <- cr_res$learner$model
  if (!inherits(fit, "coxph")) {
    stop("Cause-specific HR forest currently supports `coxph` learners.", call. = FALSE)
  }
  
  sm <- summary(fit)
  if (is.null(sm$coefficients) || nrow(sm$coefficients) == 0L) {
    stop("No regression coefficients found in fitted `coxph` model.", call. = FALSE)
  }
  
  coefs <- sm$coefficients
  ci    <- sm$conf.int
  
  df_plot <- data.frame(
    term     = rownames(coefs),
    hr       = ci[, "exp(coef)"],
    hr_low   = ci[, "lower .95"],
    hr_high  = ci[, "upper .95"],
    p_value  = coefs[, "Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
  df_plot$label <- sprintf("HR %.2f (%.2f-%.2f), p=%s",
                           df_plot$hr, df_plot$hr_low, df_plot$hr_high,
                           ifelse(df_plot$p_value < 0.001, "<0.001", sprintf("%.3f", df_plot$p_value)))
  df_plot$term  <- factor(df_plot$term, levels = rev(df_plot$term))
  
  x_max <- max(c(df_plot$hr_high, 1.5), na.rm = TRUE) * 1.45
  
  p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = .data$hr, y = .data$term)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = .data$hr_low, xmax = .data$hr_high),
                            height = 0.2, linewidth = 0.7, color = "#1B365D") +
    ggplot2::geom_point(size = 2.8, color = "#C85A32") +
    ggplot2::geom_text(ggplot2::aes(x = x_max * 0.98, label = .data$label),
                       hjust = 1, size = 3.2) +
    ggplot2::scale_x_log10(limits = c(min(c(df_plot$hr_low, 0.5), na.rm = TRUE) * 0.8, x_max)) +
    ggplot2::labs(
      title = title,
      subtitle = sprintf("Cause=%s | Events=%d | Competing=%d",
                         as.character(cr_res$cause), cr_res$n_events, cr_res$n_competing),
      x = "Cause-Specific Hazard Ratio (log scale, 95% CI)",
      y = NULL
    ) +
    ggprism::theme_prism(base_size = 11)
  
  if (isTRUE(save_plot)) {
    if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)
    plot_h <- if (is.null(height)) max(4.5, nrow(df_plot) * 0.45 + 1.8) else height
    ggplot2::ggsave(file.path(save_dir, file_name), p, width = width, height = plot_h)
  }
  
  p
}


#' Plot Cumulative Incidence Function (CIF) from Fine-Gray Model Result
#'
#' @param fg_res Result list returned by `run_finegray_cr()`.
#' @param group_var Optional column name in `fg_res$fg_data` to stratify CIF curves
#'   (default `NULL` plots overall CIF for primary and competing events).
#' @param title Plot title.
#' @param save_plot Logical; whether to save as PDF (default `FALSE`).
#' @param save_dir Output directory when `save_plot = TRUE`.
#' @param file_name Output PDF file name.
#' @param width PDF width in inches (default `8.5`).
#' @param height PDF height in inches (default `5.5`).
#'
#' @return A `ggplot` object.
#' @export
surv_plot_cif <- function(fg_res, group_var = NULL,
                          title = "Cumulative Incidence Function",
                          save_plot = FALSE,
                          save_dir = .ext_out_dir("08_advanced"),
                          file_name = "cif_curves.pdf", width = 8.5, height = 5.5) {
  if (!requireNamespace("cmprsk", quietly = TRUE))
    stop("Package 'cmprsk' is required.", call. = FALSE)
  df <- fg_res$cr_data
  if (is.null(df) || is.null(fg_res$time_col))
    stop("`fg_res$cr_data` is missing; re-run run_finegray_cr().", call. = FALSE)
  
  codes   <- c(censored = 0L, event_primary = 1L, event_competing = 2L)
  fstatus <- unname(codes[as.character(df$status_factor)])
  grp <- if (!is.null(group_var) && group_var %in% names(df)) as.character(df[[group_var]]) else rep("All", nrow(df))
  if (length(unique(grp)) > 6L) stop("`group_var` must be categorical (<= 6 levels).", call. = FALSE)
  
  ci     <- cmprsk::cuminc(ftime = df[[fg_res$time_col]], fstatus = fstatus, group = grp, cencode = 0L)
  curves <- ci[setdiff(names(ci), "Tests")]
  cif_df <- do.call(rbind, lapply(names(curves), function(nm) {
    parts <- strsplit(nm, " ", fixed = TRUE)[[1]]
    cause <- parts[length(parts)]
    data.frame(time = curves[[nm]]$time, cif = curves[[nm]]$est,
               group = paste(parts[-length(parts)], collapse = " "),
               event = if (cause == "1") "Primary" else "Competing",
               stringsAsFactors = FALSE)
  }))
  cif_df$curve_id <- paste(cif_df$group, cif_df$event, sep = " | ")
  
  p <- ggplot2::ggplot(cif_df, ggplot2::aes(x = .data$time, y = .data$cif, color = .data$curve_id)) +
    ggplot2::geom_step(linewidth = 0.9) + ggplot2::ylim(0, 1) +
    ggplot2::labs(title = title, x = "Follow-up Time", y = "Cumulative Incidence", color = NULL,
                  subtitle = sprintf("Primary=%d | Competing=%d | Censored=%d",
                                     fg_res$n_events, fg_res$n_competing, fg_res$n_censored))
  p <- p + if (requireNamespace("ggprism", quietly = TRUE)) ggprism::theme_prism(base_size = 11) else ggplot2::theme_minimal()
  
  if (isTRUE(save_plot)) ggplot2::ggsave(file.path(save_dir, file_name), p, width = width, height = height)
  p
}


# ---------------------------------------------------------------------------
# Bayesian Optimisation (with fallback to random search)
# ---------------------------------------------------------------------------
#' Tune a survival learner using Bayesian optimisation (robust fallback)
#'
#' @param object A `TaskSurv` or `PrognosiX` object.
#' @param learner_id Character; learner to tune.
#' @param tuning_budget Number of evaluations.
#' @param ... Additional arguments passed to `mlr3tuning::tnr("mbo")`.
#' @return Same structure as `surv_train_and_tune`.
#' @export
tune_with_bayes <- function(object, learner_id, tuning_budget = 30, ...) {
  .require_pkgs(c("mlr3", "mlr3proba", "mlr3tuning", "mlr3tuningspaces", "paradox"))
  if (!requireNamespace("mlr3tuning", quietly = TRUE)) {
    stop("Package 'mlr3tuning' is required. Install with: install.packages('mlr3tuning')")
  }
  if (!requireNamespace("mlr3mbo", quietly = TRUE)) {
    stop("Package 'mlr3mbo' is required. Install with: install.packages('mlr3mbo')")
  }
  if (!requireNamespace("bbotk", quietly = TRUE)) {
    stop("Package 'bbotk' is required. Install with: install.packages('bbotk')")
  }
  
  tryCatch({
    tuner <- mlr3tuning::tnr("mbo")
    tune_res <- surv_train_and_tune(object = object,
                                    learner_id = learner_id,
                                    tuning_budget = tuning_budget,
                                    tuner = tuner,
                                    ...)
    return(tune_res)
  }, error = function(e) {
    warning("Bayesian optimisation failed: ", e$message,
            ". Falling back to random search.")
    surv_train_and_tune(object = object,
                        learner_id = learner_id,
                        tuning_budget = tuning_budget,
                        ...)
  })
}

# ---------------------------------------------------------------------------
# 7. AIC Stepwise Variable Selection (Cox model)
# ---------------------------------------------------------------------------
#' Perform AIC stepwise variable selection on a Cox model
#'
#' @param object A `TaskSurv` or `PrognosiX` object.
#' @param direction One of `"both"`, `"backward"`, `"forward"` (default "both").
#' @param scope List of formulas for upper/lower scope (optional).
#' @param trace Integer; control tracing (default 0).
#' @param ... Additional arguments to `MASS::stepAIC`.
#' @return A list with selected features, the final model, and the stepwise trace.
#' @export
stepwise_variable_selection <- function(object,
                                        direction = c("both", "backward", "forward"),
                                        scope = NULL,
                                        trace = 0,
                                        ...) {
  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop("Package 'MASS' is required. Install with: install.packages('MASS')")
  }
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required. Install with: install.packages('survival')")
  }
  direction <- match.arg(direction)
  task <- surv_extract_task(object)
  data <- as.data.frame(task$data())
  time_col <- task$target_names[1]; status_col <- task$target_names[2]
  feats <- task$feature_names
  
  surv_lhs <- sprintf("survival::Surv(`%s`, `%s`)", time_col, status_col)
  rhs      <- paste(sprintf("`%s`", feats), collapse = " + ")
  
  if (direction == "forward") {
    start <- survival::coxph(stats::as.formula(paste(surv_lhs, "~ 1")), data = data)
    if (is.null(scope)) scope <- list(lower = ~ 1, upper = stats::as.formula(paste("~", rhs)))
    step_model <- MASS::stepAIC(start, scope = scope, direction = "forward", trace = trace, ...)
  } else {
    full <- survival::coxph(stats::as.formula(paste(surv_lhs, "~", rhs)), data = data)
    step_model <- MASS::stepAIC(full, scope = scope, direction = direction, trace = trace, ...)
  }
  selected_features <- gsub("`", "", attr(stats::terms(step_model), "term.labels"))
  list(selected_features = selected_features,
       model = step_model,
       call = step_model$call,
       anova = step_model$anova)
}

# ---------------------------------------------------------------------------
#  Clinical Impact Curve (with bootstrapped CIs)
#' Plot Survival Clinical Impact Curve with Bootstrap Confidence Bands
#'
#' Generates a clinical impact curve across risk thresholds at a fixed time
#' horizon by comparing the number of high-risk patients (`event_prob >= threshold`)
#' against the Kaplan-Meier (KM)-estimated number of expected events among those
#' high-risk patients, with 95% bootstrap confidence ribbons.
#'
#' @param learner A survival learner object (e.g., `mlr3proba` `LearnerSurv`)
#'   supporting `"distr"` predictions. Its `predict_type` is temporarily set to
#'   `"distr"` during execution and restored on exit.
#' @param object An object from which a survival task (`TaskSurv`) and target
#'   time/status columns can be extracted via `surv_extract_task(object)`.
#' @param thresholds Numeric vector of risk probability thresholds at which
#'   patients are classified as high risk (default `seq(0.05, 0.95, by = 0.05)`).
#' @param time_point Numeric scalar specifying the evaluation time horizon. If
#'   `NULL` (default), defaults to the median event time among subjects with
#'   `status == 1`.
#' @param n_boot Integer number of bootstrap resamples used to compute 2.5% and
#'   97.5% quantile confidence bands for high-risk counts and expected KM events
#'   (default `100`).
#' @param save_plot Logical indicating whether to save the plot as
#'   `clinical_impact.pdf` in the `"05_xai"` output directory via `.ext_out_dir()`
#'   (default `FALSE`).
#' @export
#' @return Invisibly returns the `ggplot2` object (`ggplot`) after printing it to
#'   the active graphics device.
#'
#' @examples
#' \dontrun{
#' p <- plot_clinical_impact(
#'   learner = surv_learner,
#'   object = val_object,
#'   thresholds = seq(0.1, 0.8, by = 0.1),
#'   time_point = 365,
#'   n_boot = 200,
#'   save_plot = FALSE
#' )
#' }
plot_clinical_impact <- function(learner, object,
                                 thresholds = seq(0.05, 0.95, by = 0.05),
                                 time_point = NULL, n_boot = 100,
                                 save_plot = FALSE) {
  task   <- surv_extract_task(object)
  data   <- as.data.frame(task$data())
  time   <- data[[task$target_names[1]]]
  status <- data[[task$target_names[2]]]
  if (is.null(time_point)) {
    if (!any(status == 1)) stop("No events to determine time_point.")
    time_point <- stats::median(time[status == 1])
  }
  if (!("distr" %in% learner$predict_types)) stop("Learner must support 'distr' predictions.")
  old_pt <- learner$predict_type
  on.exit(learner$predict_type <- old_pt, add = TRUE)
  learner$predict_type <- "distr"
  event_prob <- 1 - as.numeric(.extract_surv_prob(learner$predict(task)$distr, time_point, task))
  
  n <- length(event_prob); nt <- length(thresholds)
  impact <- function(idx) vapply(thresholds, function(th) {
    hi <- idx[event_prob[idx] >= th]
    tp <- if (length(hi) >= 2L)
      length(hi) * (1 - unname(.km_at(time[hi], status[hi], time_point)["surv"])) else NA_real_
    c(length(hi), tp)                      # high-risk count, KM-expected events by t
  }, numeric(2))
  
  obs <- impact(seq_len(n))
  b_hi <- b_tp <- matrix(NA_real_, nt, n_boot)
  for (b in seq_len(n_boot)) {
    m <- impact(sample.int(n, replace = TRUE)); b_hi[, b] <- m[1, ]; b_tp[, b] <- m[2, ]
  }
  q <- function(m, p) apply(m, 1, stats::quantile, probs = p, na.rm = TRUE)
  
  impact_df <- data.frame(
    threshold = thresholds,
    n_high = obs[1, ], n_high_lo = q(b_hi, 0.025), n_high_hi = q(b_hi, 0.975),
    n_tp   = obs[2, ], n_tp_lo   = q(b_tp, 0.025), n_tp_hi   = q(b_tp, 0.975))
  
  lab_hi <- "High-risk patients"
  lab_tp <- "Expected events by t among high-risk (KM)"
  cols   <- stats::setNames(c("#1f77b4", "#d62728"), c(lab_hi, lab_tp))
  
  p <- ggplot2::ggplot(impact_df, ggplot2::aes(x = threshold)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = n_high_lo, ymax = n_high_hi, fill = lab_hi), alpha = 0.2) +
    ggplot2::geom_line(ggplot2::aes(y = n_high, colour = lab_hi), linewidth = 1.2) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = n_tp_lo, ymax = n_tp_hi, fill = lab_tp), alpha = 0.2, na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = n_tp, colour = lab_tp), linewidth = 1.2, linetype = "dashed", na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = cols, name = NULL) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::labs(x = "Risk Threshold", y = "Number of Patients",
                  title = "Clinical Impact Curve (bootstrap 95% band)",
                  subtitle = paste("Evaluated at t =", round(time_point, 1)))
  p <- p + if (requireNamespace("ggprism", quietly = TRUE)) ggprism::theme_prism() else ggplot2::theme_minimal()
  
  if (save_plot) {
    ggplot2::ggsave(file.path(.ext_out_dir("05_xai"), "clinical_impact.pdf"), p, width = 8, height = 5)
  }
  print(p)
  invisible(p)
}

#' Paired Bootstrap Comparison of Survival C-Index Between Two Models
#'
#' Compares the Harrell/concordance C-index of two survival models on the same
#' task dataset using paired bootstrap resampling, returning point estimates, the
#' C-index difference, a two-sided bootstrap p-value, and a 95% confidence
#' interval. \code{compare_models_delong()} is a deprecated alias kept for backward
#' compatibility.
#'
#' @param model1 First survival model/learner supporting \code{crank} predictions
#'   (e.g., \code{mlr3proba} \code{LearnerSurv}).
#' @param model2 Second survival model/learner supporting \code{crank} predictions
#'   to compare against \code{model1}.
#' @param task A survival task (\code{TaskSurv}) or object accepted by
#'   \code{surv_extract_task(task)} containing time and event status targets.
#' @param n_boot Integer number of paired bootstrap resamples (default \code{1000}).
#' @param seed Integer random seed passed to \code{set.seed()} for reproducibility
#'   (default \code{123}).
#'
#' @return A named \code{list} containing:
#' \describe{
#'   \item{p.value}{Numeric two-sided paired bootstrap p-value (bounded below
#'     by \code{1 / (n_boot_ok + 1)} and above by \code{1}).}
#'   \item{C_index_model1}{Numeric concordance index of \code{model1} on complete
#'     observations.}
#'   \item{C_index_model2}{Numeric concordance index of \code{model2} on complete
#'     observations.}
#'   \item{difference}{Numeric C-index difference (\code{C_index_model1 - C_index_model2}).}
#'   \item{ci_lower}{Numeric 2.5\% quantile of valid bootstrap C-index differences.}
#'   \item{ci_upper}{Numeric 97.5\% quantile of valid bootstrap C-index differences.}
#'   \item{n_boot_ok}{Integer count of finite bootstrap replicates used.}
#'   \item{method}{Character string \code{"paired bootstrap"}.}
#' }
#'
#' @examples
#' \dontrun{
#' res <- compare_models_cindex(
#'   model1 = learner_a,
#'   model2 = learner_b,
#'   task = surv_task,
#'   n_boot = 1000,
#'   seed = 123
#' )
#' res$p.value
#' c(res$ci_lower, res$ci_upper)
#' }
#'
#' @rdname compare_models_cindex
#' @export
compare_models_cindex <- function(model1, model2, task, n_boot = 1000, seed = 123) {
  
  if (length(n_boot) != 1L ||
      !is.numeric(n_boot) ||
      is.na(n_boot) ||
      !is.finite(n_boot) ||
      n_boot < 100 ||
      n_boot != as.integer(n_boot)) {
    stop("n_boot must be an integer >= 100.", call. = FALSE)
  }
  task <- surv_extract_task(task)
  if (!("crank" %in% model1$predict_types)) {
    stop("model1 must support crank prediction.", call. = FALSE)
  }
  
  if (!("crank" %in% model2$predict_types)) {
    stop("model2 must support crank prediction.", call. = FALSE)
  }
  old_pt1 <- model1$predict_type
  old_pt2 <- model2$predict_type
  
  on.exit({
    model1$predict_type <- old_pt1
    model2$predict_type <- old_pt2
  }, add = TRUE)
  
  model1$predict_type <- "crank"
  model2$predict_type <- "crank"
  
  p1 <- as.numeric(model1$predict(task)$crank)
  p2 <- as.numeric(model2$predict(task)$crank)
  d  <- as.data.frame(task$data())
  time <- d[[task$target_names[1]]]; status <- d[[task$target_names[2]]]
  ok <- stats::complete.cases(p1, p2, time, status)
  if (sum(ok) < 10L) stop("Too few valid observations for comparison.")
  p1 <- p1[ok]; p2 <- p2[ok]; time <- time[ok]; status <- status[ok]
  
  cidx <- function(r, t, s)
    unname(survival::concordance(survival::Surv(t, s) ~ r, reverse = TRUE)$concordance)
  c1 <- cidx(p1, time, status); c2 <- cidx(p2, time, status)
  
  if (length(p1) != task$nrow || length(p2) != task$nrow) {
    stop("Prediction length does not match task rows.", call. = FALSE)
  }
  
  set.seed(seed)
  n <- length(p1)
  diffs <- vapply(seq_len(n_boot), function(b) {
    i <- sample.int(n, replace = TRUE)       # same patients for both models (paired)
    tryCatch(cidx(p1[i], time[i], status[i]) - cidx(p2[i], time[i], status[i]),
             error = function(e) NA_real_)
  }, numeric(1))
  diffs <- diffs[is.finite(diffs)]
  if (length(diffs) < 0.5 * n_boot) warning("Many bootstrap replicates failed.")
  pval <- min(1, max(2 * min(mean(diffs <= 0), mean(diffs >= 0)), 1 / (length(diffs) + 1)))
  
  list(p.value = pval, C_index_model1 = c1, C_index_model2 = c2, difference = c1 - c2,
       ci_lower = unname(stats::quantile(diffs, 0.025)),
       ci_upper = unname(stats::quantile(diffs, 0.975)),
       n_boot_ok = length(diffs), method = "paired bootstrap")
}

#' Evaluate Survival Feature Selection Using Nested Cross-Validation
#'
#' Performs nested cross-validation to evaluate an algorithm-specific
#' univariate Cox screening and top-N feature selection strategy.
#'
#' In each outer training set, inner cross-validation independently performs
#' univariate Cox screening and compares candidate top-N feature sets.
#' The optimal top-N is then used to re-screen the complete outer training
#' set before fitting the learner and evaluating it on the untouched outer
#' test set.
#'
#' After outer evaluation, an additional and independent inner
#' cross-validation is performed on the complete development dataset to
#' determine the final top-N value. Univariate Cox screening is then repeated
#' on the complete development dataset to obtain the final feature set.
#'
#' Hyperparameter tuning is not included in this procedure. The outer
#' cross-validation therefore evaluates the feature selection strategy
#' using the learner's current/default parameter settings.
#'
#' @param object A \code{PrognosiX} object or an \code{mlr3proba::TaskSurv}.
#' @param learner_id Character. An mlr3 survival learner ID, such as
#'   \code{"surv.coxph"} or \code{"surv.ranger"}.
#' @param top_n_grid Integer vector. Candidate numbers of features to retain.
#'   Values larger than the available number of features are automatically
#'   capped. Default is \code{c(5, 10, 20, 30, 50)}.
#' @param outer_folds Integer. Number of outer cross-validation folds.
#'   Default is 5.
#' @param inner_folds Integer. Number of inner cross-validation folds.
#'   Default is 5.
#' @param p_adjust_method Character. Multiple-testing adjustment method used
#'   to rank features. Supported methods are those accepted by
#'   \code{stats::p.adjust()}. Default is \code{"BH"}.
#' @param min_inner_success Numeric between 0 and 1. Minimum proportion of
#'   successful inner folds required for a candidate top-N value to be
#'   considered. Default is 0.6.
#' @param seed Integer. Random seed used for resampling. The caller's
#'   original random-number-generator state is restored on exit.
#' @param verbose Logical. Whether to print progress messages.
#'
#' @return A list containing:
#' \describe{
#'   \item{outer_results}{Performance, selected top-N, and selected features
#'     for each outer fold.}
#'   \item{summary}{Summary of outer-fold C-index values.}
#'   \item{top_n_results}{Top-N comparison results from the independent
#'     final development-set inner cross-validation.}
#'   \item{inner_results}{Fold-level results from final inner cross-validation.}
#'   \item{final_top_n}{Top-N value selected using the complete development set.}
#'   \item{final_features}{Final features selected from the complete
#'     development set.}
#'   \item{final_screening}{Univariate Cox screening results for all
#'     development-set features.}
#'   \item{feature_frequency}{Frequency of each feature selected across
#'     successful outer folds.}
#'   \item{error_log}{Errors encountered during screening or model fitting.}
#'   \item{settings}{Analysis settings.}
#' }
#'
#' @details
#' The outer test folds are not used for feature screening, top-N selection,
#' or model fitting. The final development-set feature selection is performed
#' separately and does not reuse outer-fold test performance.
#'
#' The outer cross-validation evaluates the specified learner with its
#' current parameter settings. It does not evaluate a complete
#' hyperparameter-tuning procedure. If the learner was selected using
#' cross-validation on the same development dataset, the outer results should
#' not be interpreted as an unbiased evaluation of the preceding
#' algorithm-selection process.
#'
#' @examples
#' \dontrun{
#' result <- surv_nested_cv_evaluation(
#'   object = task,
#'   learner_id = "surv.coxph",
#'   top_n_grid = c(5, 10, 20, 30),
#'   outer_folds = 5,
#'   inner_folds = 5
#' )
#'
#' result$summary
#' result$final_top_n
#' result$final_features
#' }
#'
#' @export
surv_nested_cv_evaluation <- function(
    object,
    learner_id,
    top_n_grid = c(5L, 10L, 20L, 30L, 50L),
    outer_folds = 5L,
    inner_folds = 5L,
    p_adjust_method = "BH",
    min_inner_success = 0.6,
    seed = 2026L,
    verbose = TRUE
) {
  
  .require_pkgs(c(
    "mlr3",
    "mlr3proba",
    "survival"
  ))
  .check_prognosis_packages()
  
  # ---------------------------------------------------------------------------
  # 1. Validate arguments and extract data
  # ---------------------------------------------------------------------------
  
  if (missing(learner_id) ||
      !is.character(learner_id) ||
      length(learner_id) != 1L ||
      is.na(learner_id) ||
      !nzchar(learner_id)) {
    stop("'learner_id' must be one non-empty character string.",
         call. = FALSE)
  }
  
  outer_folds <- as.integer(outer_folds)
  inner_folds <- as.integer(inner_folds)
  seed <- as.integer(seed)
  
  if (length(outer_folds) != 1L || is.na(outer_folds) ||
      outer_folds < 2L) {
    stop("'outer_folds' must be an integer >= 2.", call. = FALSE)
  }
  
  if (length(inner_folds) != 1L || is.na(inner_folds) ||
      inner_folds < 2L) {
    stop("'inner_folds' must be an integer >= 2.", call. = FALSE)
  }
  
  if (!is.numeric(min_inner_success) ||
      length(min_inner_success) != 1L ||
      !is.finite(min_inner_success) ||
      min_inner_success <= 0 ||
      min_inner_success > 1) {
    stop("'min_inner_success' must be in the interval (0, 1].",
         call. = FALSE)
  }
  
  if (!is.character(p_adjust_method) ||
      length(p_adjust_method) != 1L ||
      is.na(p_adjust_method) ||
      !p_adjust_method %in% stats::p.adjust.methods) {
    stop("'p_adjust_method' must be a valid stats::p.adjust method.",
         call. = FALSE)
  }
  
  if (!is.numeric(top_n_grid) ||
      length(top_n_grid) == 0L ||
      anyNA(top_n_grid) ||
      any(!is.finite(top_n_grid)) ||
      any(top_n_grid < 1) ||
      any(top_n_grid != as.integer(top_n_grid))) {
    stop("'top_n_grid' must contain positive integers.",
         call. = FALSE)
  }
  
  top_n_grid <- sort(unique(as.integer(top_n_grid)))
  
  task <- surv_extract_task(object)
  
  dat <- as.data.frame(task$data())
  
  target_names <- task$target_names
  
  if (length(target_names) != 2L) {
    stop("The TaskSurv object must contain exactly two survival targets.",
         call. = FALSE)
  }
  
  time_col <- target_names[1L]
  event_col <- target_names[2L]
  
  if (!all(c(time_col, event_col) %in% names(dat))) {
    stop("Could not identify survival time and event columns.",
         call. = FALSE)
  }
  
  feature_names <- setdiff(names(dat), c(time_col, event_col))
  
  if (length(feature_names) < 1L) {
    stop("No predictor features are available.", call. = FALSE)
  }
  
  # The current training pipeline expects binary 0/1 event coding.
  time <- dat[[time_col]]
  event <- dat[[event_col]]
  
  if (is.factor(event) || is.character(event)) {
    event_chr <- as.character(event)
    event_num <- suppressWarnings(as.numeric(event_chr))
    
    if (anyNA(event_num)) {
      stop(
        "The event column must be coded as 0/1 or as factor levels '0' and '1'.",
        call. = FALSE
      )
    }
    
    event <- event_num
  } else if (is.logical(event)) {
    event <- as.integer(event)
  }
  
  if (!is.numeric(time) ||
      anyNA(time) ||
      any(!is.finite(time)) ||
      any(time < 0)) {
    stop("Survival time must be numeric, finite, non-missing, and non-negative.",
         call. = FALSE)
  }
  
  if (!is.numeric(event) ||
      anyNA(event) ||
      !all(event %in% c(0, 1))) {
    stop("Event status must contain only 0 and 1 without missing values.",
         call. = FALSE)
  }
  
  event <- as.integer(event)
  
  n_events <- sum(event == 1L)
  n_censored <- sum(event == 0L)
  
  if (n_events < 2L || n_censored < 1L) {
    stop(
      "At least two observed events and one censored observation are required.",
      call. = FALSE
    )
  }
  
  # Explicitly reject missing/non-finite predictors rather than silently
  # allowing different folds or learners to use different observations.
  for (nm in feature_names) {
    
    x <- dat[[nm]]
    
    if (anyNA(x)) {
      stop(sprintf("Feature '%s' contains missing values.", nm),
           call. = FALSE)
    }
    
    if (is.numeric(x) && any(!is.finite(x))) {
      stop(sprintf("Feature '%s' contains non-finite values.", nm),
           call. = FALSE)
    }
    
    if (inherits(x, c("Date", "POSIXct", "POSIXlt"))) {
      stop(
        sprintf("Feature '%s' has an unsupported date/time class.", nm),
        call. = FALSE
      )
    }
    
    if (is.character(x)) {
      dat[[nm]] <- factor(x)
    }
    
    if (is.logical(x)) {
      dat[[nm]] <- factor(x)
    }
    
    if (is.list(dat[[nm]])) {
      stop(sprintf("Feature '%s' has an unsupported list column.", nm),
           call. = FALSE)
    }
  }
  
  # Rebuild a clean data frame with explicit 0/1 event coding.
  dat[[event_col]] <- event
  
  top_n_grid <- top_n_grid[top_n_grid <= length(feature_names)]
  
  if (length(top_n_grid) == 0L) {
    stop("All values in 'top_n_grid' exceed the number of available features.",
         call. = FALSE)
  }
  
  # Preserve caller RNG state.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  
  if (had_seed) {
    old_seed <- get(".Random.seed", envir = .GlobalEnv)
  }
  
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv,
                      inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  
  set.seed(seed)
  
  error_log <- list()
  
  log_error <- function(stage, fold, top_n, message) {
    error_log[[length(error_log) + 1L]] <<- data.frame(
      stage = as.character(stage),
      fold = as.integer(fold),
      top_n = as.integer(top_n),
      message = as.character(message),
      stringsAsFactors = FALSE
    )
  }
  
  if (isTRUE(verbose)) {
    message(
      sprintf(
        "[Nested CV] Learner: %s | Outer folds: %d | Inner folds: %d",
        learner_id, outer_folds, inner_folds
      )
    )
  }
  
  # ---------------------------------------------------------------------------
  # 2. Internal helper: univariate Cox screening
  # ---------------------------------------------------------------------------
  
  screen_features <- function(data) {
    
    results <- vector("list", length(feature_names))
    
    for (i in seq_along(feature_names)) {
      
      nm <- feature_names[i]
      
      x <- data[[nm]]
      
      if (length(unique(x)) < 2L) {
        results[[i]] <- data.frame(
          feature = nm,
          p_value = NA_real_,
          stringsAsFactors = FALSE
        )
        next
      }
      
      cox_data <- data.frame(
        .time = data[[time_col]],
        .event = data[[event_col]],
        .x = x
      )
      
      fit_result <- tryCatch({
        
        fit_null <- survival::coxph(
          survival::Surv(.time, .event) ~ 1,
          data = cox_data,
          ties = "efron"
        )
        
        fit_full <- survival::coxph(
          survival::Surv(.time, .event) ~ .x,
          data = cox_data,
          ties = "efron"
        )
        
        ll_null <- stats::logLik(fit_null)
        ll_full <- stats::logLik(fit_full)
        
        df_diff <- attr(ll_full, "df") - attr(ll_null, "df")
        
        if (!is.finite(df_diff) || df_diff <= 0) {
          NA_real_
        } else {
          
          lr_stat <- 2 * (
            as.numeric(ll_full) - as.numeric(ll_null)
          )
          
          if (!is.finite(lr_stat) || lr_stat < 0) {
            NA_real_
          } else {
            stats::pchisq(
              lr_stat,
              df = df_diff,
              lower.tail = FALSE
            )
          }
        }
        
      }, error = function(e) {
        NA_real_
      })
      
      results[[i]] <- data.frame(
        feature = nm,
        p_value = as.numeric(fit_result),
        stringsAsFactors = FALSE
      )
    }
    
    screening <- do.call(rbind, results)
    
    screening$p_adjusted <- stats::p.adjust(
      screening$p_value,
      method = p_adjust_method
    )
    
    screening <- screening[
      order(
        is.na(screening$p_adjusted),
        screening$p_adjusted,
        screening$p_value,
        screening$feature
      ),
      ,
      drop = FALSE
    ]
    
    rownames(screening) <- NULL
    
    screening$rank <- seq_len(nrow(screening))
    
    screening
  }
  
  # ---------------------------------------------------------------------------
  # 3. Internal helper: create resampling splits
  # ---------------------------------------------------------------------------
  
  make_splits <- function(data, folds, stage) {
    
    if (nrow(data) < folds) {
      stop(sprintf(
        "%s: number of observations is smaller than the number of folds.",
        stage
      ), call. = FALSE)
    }
    
    split_task <- surv_create_surv_task(
      data = data,
      time_col = time_col,
      event_col = event_col,
      id = paste0("split_", stage)
    )
    
    rs <- mlr3::rsmp("cv", folds = folds)
    
    rs$instantiate(split_task)
    
    row_ids <- split_task$row_ids
    
    splits <- vector("list", rs$iters)
    
    for (i in seq_len(rs$iters)) {
      
      train_ids <- rs$train_set(i)
      test_ids <- rs$test_set(i)
      
      train_idx <- match(train_ids, row_ids)
      test_idx <- match(test_ids, row_ids)
      
      if (anyNA(train_idx) || anyNA(test_idx)) {
        stop("Could not map resampling row IDs to the original data.",
             call. = FALSE)
      }
      
      splits[[i]] <- list(
        train = train_idx,
        test = test_idx
      )
    }
    
    splits
  }
  
  # ---------------------------------------------------------------------------
  # 4. Internal helper: fit learner and calculate C-index
  # ---------------------------------------------------------------------------
  
  fit_and_score <- function(train_data, test_data, features) {
    
    if (length(features) == 0L) {
      return(list(score = NA_real_,
                  error = "No features selected."))
    }
    
    train_df <- train_data[
      ,
      c(time_col, event_col, features),
      drop = FALSE
    ]
    
    test_df <- test_data[
      ,
      c(time_col, event_col, features),
      drop = FALSE
    ]
    
    train_task <- tryCatch(
      surv_create_surv_task(
        data = train_df,
        time_col = time_col,
        event_col = event_col,
        id = paste0("train_", sample.int(1e8, 1L))
      ),
      error = function(e) e
    )
    
    if (inherits(train_task, "error")) {
      return(list(score = NA_real_, error = conditionMessage(train_task)))
    }
    
    test_task <- tryCatch(
      surv_create_surv_task(
        data = test_df,
        time_col = time_col,
        event_col = event_col,
        id = paste0("test_", sample.int(1e8, 1L))
      ),
      error = function(e) e
    )
    
    if (inherits(test_task, "error")) {
      return(list(score = NA_real_, error = conditionMessage(test_task)))
    }
    
    result <- tryCatch({
      
      learner <- surv_get_learner(
        learner_id = learner_id,
        task = train_task
      )
      
      learner$train(train_task)
      
      prediction <- learner$predict(test_task)
      
      score <- prediction$score(
        mlr3::msr("surv.cindex")
      )
      
      if (length(score) != 1L || !is.finite(score)) {
        stop("The C-index is not finite.")
      }
      
      as.numeric(score)
      
    }, error = function(e) e)
    
    if (inherits(result, "error")) {
      return(list(
        score = NA_real_,
        error = conditionMessage(result)
      ))
    }
    
    list(score = result, error = NA_character_)
  }
  
  # ---------------------------------------------------------------------------
  # 5. Internal helper: evaluate candidate top-N values using inner CV
  # ---------------------------------------------------------------------------
  
  evaluate_top_n <- function(data, splits, stage) {
    
    n_grid <- length(top_n_grid)
    
    fold_scores <- matrix(
      NA_real_,
      nrow = length(splits),
      ncol = n_grid,
      dimnames = list(
        paste0("Fold", seq_along(splits)),
        paste0("Top", top_n_grid)
      )
    )
    
    fold_selected <- vector("list", length(splits))
    
    for (i in seq_along(splits)) {
      
      train_data <- data[splits[[i]]$train, , drop = FALSE]
      valid_data <- data[splits[[i]]$test, , drop = FALSE]
      
      screening <- screen_features(train_data)
      
      ranked_features <- screening$feature[
        is.finite(screening$p_adjusted)
      ]
      
      if (length(ranked_features) == 0L) {
        log_error(
          stage, i, NA_integer_,
          "No features could be ranked in this inner training fold."
        )
        next
      }
      
      fold_selected[[i]] <- list(
        screening = screening,
        ranked_features = ranked_features
      )
      
      for (j in seq_along(top_n_grid)) {
        
        n_keep <- min(top_n_grid[j], length(ranked_features))
        
        selected <- ranked_features[seq_len(n_keep)]
        
        fit_result <- fit_and_score(
          train_data = train_data,
          test_data = valid_data,
          features = selected
        )
        
        fold_scores[i, j] <- fit_result$score
        
        if (!is.finite(fit_result$score)) {
          log_error(
            stage, i, top_n_grid[j],
            fit_result$error
          )
        }
      }
    }
    
    min_success <- max(
      2L,
      ceiling(length(splits) * min_inner_success)
    )
    
    summary_list <- lapply(seq_along(top_n_grid), function(j) {
      
      scores <- fold_scores[, j]
      scores <- scores[is.finite(scores)]
      
      data.frame(
        top_n = top_n_grid[j],
        mean_cindex = if (length(scores) >= min_success) {
          mean(scores)
        } else {
          NA_real_
        },
        sd_cindex = if (length(scores) >= 2L) {
          stats::sd(scores)
        } else {
          NA_real_
        },
        successful_folds = length(scores),
        total_folds = length(splits),
        stringsAsFactors = FALSE
      )
    })
    
    top_n_results <- do.call(rbind, summary_list)
    
    eligible <- which(is.finite(top_n_results$mean_cindex))
    
    if (length(eligible) == 0L) {
      best_top_n <- NA_integer_
    } else {
      
      # Deterministic tie-breaking: prefer fewer features.
      best_order <- order(
        -top_n_results$mean_cindex[eligible],
        top_n_results$top_n[eligible]
      )
      
      best_top_n <- top_n_results$top_n[
        eligible[best_order[1L]]
      ]
    }
    
    list(
      top_n_results = top_n_results,
      fold_scores = fold_scores,
      fold_selected = fold_selected,
      best_top_n = best_top_n
    )
  }
  
  # ---------------------------------------------------------------------------
  # 6. Outer cross-validation: evaluate the feature selection strategy
  # ---------------------------------------------------------------------------
  
  outer_splits <- make_splits(
    data = dat,
    folds = outer_folds,
    stage = "outer"
  )
  
  outer_results <- vector("list", length(outer_splits))
  
  for (i in seq_along(outer_splits)) {
    
    if (isTRUE(verbose)) {
      message(sprintf(
        "[Outer CV] Fold %d/%d",
        i, length(outer_splits)
      ))
    }
    
    outer_train <- dat[
      outer_splits[[i]]$train,
      ,
      drop = FALSE
    ]
    
    outer_test <- dat[
      outer_splits[[i]]$test,
      ,
      drop = FALSE
    ]
    
    inner_splits <- tryCatch(
      make_splits(
        data = outer_train,
        folds = inner_folds,
        stage = paste0("outer_", i)
      ),
      error = function(e) e
    )
    
    if (inherits(inner_splits, "error")) {
      
      log_error(
        "outer_inner_resampling",
        i,
        NA_integer_,
        conditionMessage(inner_splits)
      )
      
      outer_results[[i]] <- data.frame(
        fold = i,
        top_n = NA_integer_,
        cindex = NA_real_,
        n_features = 0L,
        features = I(list(character(0))),
        stringsAsFactors = FALSE
      )
      
      next
    }
    
    inner_result <- evaluate_top_n(
      data = outer_train,
      splits = inner_splits,
      stage = paste0("outer_", i, "_inner")
    )
    
    best_top_n <- inner_result$best_top_n
    
    if (is.na(best_top_n)) {
      
      log_error(
        "outer_top_n_selection",
        i,
        NA_integer_,
        "No top-N candidate met the minimum successful-fold requirement."
      )
      
      outer_results[[i]] <- data.frame(
        fold = i,
        top_n = NA_integer_,
        cindex = NA_real_,
        n_features = 0L,
        features = I(list(character(0))),
        stringsAsFactors = FALSE
      )
      
      next
    }
    
    # Re-screen the complete outer training set.
    outer_screening <- screen_features(outer_train)
    
    outer_ranked <- outer_screening$feature[
      is.finite(outer_screening$p_adjusted)
    ]
    
    n_keep <- min(best_top_n, length(outer_ranked))
    
    selected_features <- if (n_keep > 0L) {
      outer_ranked[seq_len(n_keep)]
    } else {
      character(0)
    }
    
    outer_fit <- fit_and_score(
      train_data = outer_train,
      test_data = outer_test,
      features = selected_features
    )
    
    if (!is.finite(outer_fit$score)) {
      log_error(
        "outer_evaluation",
        i,
        best_top_n,
        outer_fit$error
      )
    }
    
    outer_results[[i]] <- data.frame(
      fold = i,
      top_n = best_top_n,
      cindex = outer_fit$score,
      n_features = length(selected_features),
      features = I(list(selected_features)),
      stringsAsFactors = FALSE
    )
  }
  
  outer_results <- do.call(rbind, outer_results)
  rownames(outer_results) <- NULL
  
  valid_outer <- outer_results$cindex[
    is.finite(outer_results$cindex)
  ]
  
  outer_summary <- data.frame(
    learner_id = learner_id,
    successful_folds = length(valid_outer),
    total_folds = outer_folds,
    mean_cindex = if (length(valid_outer)) {
      mean(valid_outer)
    } else {
      NA_real_
    },
    sd_cindex = if (length(valid_outer) >= 2L) {
      stats::sd(valid_outer)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
  
  # ---------------------------------------------------------------------------
  # 7. Final feature-number selection using the complete development dataset
  # ---------------------------------------------------------------------------
  
  if (isTRUE(verbose)) {
    message(
      "[Final selection] Running an independent inner CV on the complete development dataset."
    )
  }
  
  final_splits <- make_splits(
    data = dat,
    folds = inner_folds,
    stage = "final"
  )
  
  final_inner <- evaluate_top_n(
    data = dat,
    splits = final_splits,
    stage = "final_inner"
  )
  
  final_top_n <- final_inner$best_top_n
  
  if (is.na(final_top_n)) {
    stop(
      paste0(
        "Final top-N selection failed: no candidate met the minimum ",
        "successful-fold requirement. Check 'error_log' by relaxing ",
        "'min_inner_success', changing the fold settings, or reviewing ",
        "the learner and data."
      ),
      call. = FALSE
    )
  }
  
  # Re-screen all development data to obtain final features.
  final_screening <- screen_features(dat)
  
  final_ranked <- final_screening$feature[
    is.finite(final_screening$p_adjusted)
  ]
  
  final_n_keep <- min(final_top_n, length(final_ranked))
  
  if (final_n_keep < 1L) {
    stop("No valid final features were obtained from Cox screening.",
         call. = FALSE)
  }
  
  final_features <- final_ranked[
    seq_len(final_n_keep)
  ]
  
  final_screening$selected <- final_screening$feature %in% final_features
  
  # ---------------------------------------------------------------------------
  # 8. Feature selection frequency across outer folds
  # ---------------------------------------------------------------------------
  
  successful_feature_sets <- outer_results$features[
    is.finite(outer_results$cindex)
  ]
  
  if (length(successful_feature_sets) > 0L) {
    
    selected_all <- unlist(
      successful_feature_sets,
      use.names = FALSE
    )
    
    feature_frequency <- as.data.frame(
      table(selected_all),
      stringsAsFactors = FALSE
    )
    
    names(feature_frequency) <- c(
      "feature",
      "selected_folds"
    )
    
    feature_frequency$frequency <- (
      feature_frequency$selected_folds /
        length(successful_feature_sets)
    )
    
    feature_frequency <- feature_frequency[
      order(
        -feature_frequency$frequency,
        feature_frequency$feature
      ),
      ,
      drop = FALSE
    ]
    
    rownames(feature_frequency) <- NULL
    
  } else {
    
    feature_frequency <- data.frame(
      feature = character(0),
      selected_folds = integer(0),
      frequency = numeric(0),
      stringsAsFactors = FALSE
    )
  }
  
  # ---------------------------------------------------------------------------
  # 9. Collect error log and return
  # ---------------------------------------------------------------------------
  
  if (length(error_log)) {
    error_log_df <- do.call(rbind, error_log)
    rownames(error_log_df) <- NULL
  } else {
    error_log_df <- data.frame(
      stage = character(0),
      fold = integer(0),
      top_n = integer(0),
      message = character(0),
      stringsAsFactors = FALSE
    )
  }
  
  settings <- list(
    learner_id = learner_id,
    top_n_grid = top_n_grid,
    outer_folds = outer_folds,
    inner_folds = inner_folds,
    p_adjust_method = p_adjust_method,
    min_inner_success = min_inner_success,
    seed = seed,
    n = nrow(dat),
    n_events = n_events,
    n_censored = n_censored,
    n_candidate_features = length(feature_names),
    tuning_included = FALSE
  )
  
  result <- list(
    outer_results = outer_results,
    summary = outer_summary,
    top_n_results = final_inner$top_n_results,
    inner_results = final_inner$fold_scores,
    final_top_n = final_top_n,
    final_features = final_features,
    final_screening = final_screening,
    feature_frequency = feature_frequency,
    error_log = error_log_df,
    settings = settings
  )
  
  class(result) <- c(
    "surv_nested_cv_evaluation",
    "list"
  )
  
  if (isTRUE(verbose)) {
    message(
      sprintf(
        paste0(
          "[Completed] Outer C-index = %s | ",
          "Final Top N = %d | Final features = %d"
        ),
        if (is.finite(outer_summary$mean_cindex)) {
          sprintf("%.4f", outer_summary$mean_cindex)
        } else {
          "NA"
        },
        final_top_n,
        length(final_features)
      )
    )
  }
  
  result
}


######
#' Run the Full Survival Modelling Strategy on One Task
#'
#' @description
#' Executes Step 1 (feature screening) -> Step 2 (learner selection) ->
#' Step 3 (Top-N by univariable Cox) -> Step 4 (tuning + final fit) on a
#' single \code{TaskSurv}. Intended for the outer-training sets of
#' \code{\link{surv_nested_cv_strategy}} and for the deployment fit on the
#' full development set. Every analytical step delegates to an exported
#' \code{icare} function; this wrapper only sequences them.
#'
#' @details
#' \strong{Step 1} calls \code{\link{surv_feature_selection_multi}} with the
#' requested selectors (default: \code{uni_cox + lasso}). If the vote returns
#' fewer than two candidates, the function falls back to the ranked
#' \code{support_frequency}; if that also fails it raises an error, which the
#' caller catches and records in its error log.
#'
#' \strong{Step 2} calls \code{\link{surv_benchmark_learners}} +
#' \code{\link{surv_summarize_benchmark}}. Folds are stratified on the event
#' indicator when possible. The decision rule uses a pre-declared
#' \code{tie_margin} and a \code{simple_order} that prefers the simpler model
#' when several learners are within the margin.
#'
#' \strong{Step 3} ranks candidates by univariable Cox p-value using
#' \code{\link{surv_filter_features_clinical}} and keeps the top
#' \code{fixed_top_n}. This \code{fixed_top_n} is a pre-registered constant,
#' not chosen per fold.
#'
#' \strong{Step 4} calls \code{\link{surv_train_and_tune}}, which performs
#' random-search tuning then refits the learner on the supplied task. When
#' \code{tune = FALSE}, the learner is built with
#' \code{\link{surv_get_learner}} and trained with default hyperparameters.
#'
#' @param task A \code{TaskSurv} (already restricted to the training rows).
#' @param learner_ids Character vector of mlr3 learner IDs.
#' @param fs_methods Character vector of selector names passed to
#'   \code{surv_feature_selection_multi()}. Default: \code{c("uni_cox","lasso")}.
#' @param fixed_top_n Integer; number of features to keep in Step 3.
#' @param fs_p_threshold Numeric; p-value cutoff in Step 1.
#' @param fs_freq_cutoff Integer; how many selectors must agree in Step 1.
#' @param stability_reps Integer; subsample repeats for the stability selector.
#' @param stability_cutoff Numeric; stability threshold.
#' @param tuning_budget Integer; number of random-search evaluations in Step 4.
#' @param tune Logical; if \code{FALSE}, skip hyperparameter search.
#' @param tune_repeats Integer; CV repeats inside the tuner.
#' @param tie_margin Numeric; learners within this margin of the best CV
#'   C-index are considered tied.
#' @param simple_order Character; order of preference when breaking ties.
#' @param inner_folds,inner_repeats Integers; resampling used inside Step 2.
#' @param seed Integer; per-call seed.
#'
#' @return A list with elements:
#'   \itemize{
#'     \item \code{learner}: the fitted mlr3 learner;
#'     \item \code{learner_id}: the selected learner ID;
#'     \item \code{features}: the final feature vector;
#'     \item \code{best_params}: tuned hyperparameters (empty when
#'       \code{tune = FALSE});
#'     \item \code{cv_performance}: the tuner objective (optimistic);
#'     \item \code{candidate_set}: output of Step 1;
#'     \item \code{bench_summary}: leaderboard from Step 2.
#'   }
#' @keywords internal
.surv_fit_pipeline <- function(task, learner_ids,
                               fs_methods = c("uni_cox", "lasso"),
                               fixed_top_n, fs_p_threshold, fs_freq_cutoff,
                               stability_reps, stability_cutoff,
                               tuning_budget, tune, tune_repeats,
                               tie_margin, simple_order,
                               inner_folds, inner_repeats, seed) {
  if (!inherits(task, "TaskSurv")) stop(".surv_fit_pipeline: 'task' must be a TaskSurv")
  if (!length(learner_ids))       stop(".surv_fit_pipeline: 'learner_ids' is empty")
  set.seed(seed)
  tn <- task$target_names
  ev <- tn[2L]
  
  # ---- Step 1: feature screening ------------------------------------------
  fs <- tryCatch(
    surv_feature_selection_multi(
      object = task, methods = fs_methods,
      p_threshold = fs_p_threshold, p_adjust_method = "BH",
      top_ratio = min(0.5, max(0.05, 20 / length(task$feature_names))),
      combine = "freq", freq_cutoff = fs_freq_cutoff, use_boruta = FALSE,
      glmnet_lambda = "min", stability_reps = stability_reps,
      stability_cutoff = stability_cutoff, ntree = 300L, xgb_nrounds = 80L,
      seed = seed, verbose = FALSE),
    error = function(e) stop("Step 1 (feature screening) failed: ", conditionMessage(e),
                             call. = FALSE))
  
  cand <- intersect(fs$selected, task$feature_names)
  if (length(cand) < 2L && !is.null(fs$support_frequency)) {
    sf <- sort(fs$support_frequency, decreasing = TRUE, na.last = NA)
    cand <- intersect(names(sf), task$feature_names)
  }
  if (length(cand) < 2L)
    stop("Step 1 returned <2 candidates; cannot continue.", call. = FALSE)
  cand <- head(cand, 20L)
  
  # ---- Step 2: learner selection ------------------------------------------
  tb <- task$clone(deep = TRUE)$select(cand)
  if (!ev %in% tb$col_roles$stratum)
    tb$set_col_roles(ev, add_to = "stratum")
  
  bench <- tryCatch(
    surv_benchmark_learners(
      object = tb, learner_ids = learner_ids, tune = FALSE,
      resampling = mlr3::rsmp("repeated_cv", folds = inner_folds,
                              repeats = inner_repeats),
      measures = list(mlr3::msr("surv.cindex"))),
    error = function(e) stop("Step 2 (benchmark) failed: ", conditionMessage(e),
                             call. = FALSE))
  
  bsum <- surv_summarize_benchmark(bench)
  if (!is.data.frame(bsum) || nrow(bsum) == 0L)
    stop("Step 2 produced an empty leaderboard.", call. = FALSE)
  if (!all(c("learner", "cv_score") %in% names(bsum)))
    stop("Step 2 leaderboard lacks required columns.", call. = FALSE)
  
  best <- bsum$cv_score[1L]
  tied <- bsum$learner[!is.na(bsum$cv_score) & bsum$cv_score >= best - tie_margin]
  if (!length(tied)) tied <- bsum$learner[1L]
  rk <- match(tied, simple_order); rk[is.na(rk)] <- length(simple_order) + 1L
  learner_id <- tied[which.min(rk)]
  
  # ---- Step 3: top-N by univariable Cox -----------------------------------
  uni <- tryCatch(
    surv_filter_features_clinical(object = task, p_threshold = 1.01,
                                  features = cand, include_clinical = FALSE),
    error = function(e) NULL)
  
  feats <- character(0)
  if (!is.null(uni) && is.data.frame(uni$table) && nrow(uni$table) > 0L) {
    pcol <- grep("^p$|^p_|^p\\.", names(uni$table), ignore.case = TRUE,
                 value = TRUE)[1L]
    vcol <- grep("var|feature|term|name", names(uni$table), ignore.case = TRUE,
                 value = TRUE)[1L]
    if (!is.na(vcol)) {
      ord <- if (!is.na(pcol))
        as.character(uni$table[[vcol]][order(uni$table[[pcol]])])
      else as.character(uni$table[[vcol]])
      feats <- head(intersect(ord, cand), fixed_top_n)
    } else {
      feats <- head(intersect(as.character(uni$table[[1L]]), cand), fixed_top_n)
    }
  }
  if (length(feats) < 2L) feats <- head(cand, fixed_top_n)  # robust fallback
  
  # ---- Step 4: tuning + final fit -----------------------------------------
  sub <- task$clone(deep = TRUE)$select(feats)
  if (isTRUE(tune)) {
    tuned <- tryCatch(
      surv_train_and_tune(object = sub, learner_id = learner_id,
                          tuning_budget = tuning_budget,
                          seed = seed, repeats = tune_repeats),
      error = function(e) stop("Step 4 (tuning) failed: ", conditionMessage(e),
                               call. = FALSE))
  } else {
    lrn <- surv_get_learner(learner_id, sub)
    lrn$train(sub)
    tuned <- list(learner = lrn, best_params = list(),
                  cv_performance = NA_real_, tuning_result = NULL)
  }
  
  list(learner = tuned$learner, learner_id = learner_id, features = feats,
       best_params = tuned$best_params, cv_performance = tuned$cv_performance,
       candidate_set = cand, bench_summary = bsum)
}

#' Full Nested Cross-Validation for a Survival Modelling Strategy
#'
#' @description
#' Evaluates a complete survival modelling \strong{strategy} — feature
#' screening, learner selection, Top-N selection, and hyperparameter tuning —
#' with an outer cross-validation loop. Each outer fold runs
#' \code{\link{.surv_fit_pipeline}} on its training portion only, then
#' predicts once on the held-out portion. The outer test folds never
#' participate in any selection or tuning decision.
#'
#' @details
#' The reported \code{mean_cindex} therefore reflects the strategy as a whole,
#' not just one learner's default performance. It is expected to be lower
#' (by roughly 0.01–0.03) than the corresponding value from
#' \code{\link{surv_nested_cv_evaluation}}, which conditions on a single
#' already-selected learner. This difference is the honest cost of accounting
#' for algorithm-selection uncertainty.
#'
#' After the outer loop, the function fits one \strong{deployment model} on
#' the full development set. This deployment fit is used for downstream
#' prediction; it is not part of any performance estimate.
#'
#' Fold-level failures are isolated: a failing fold writes a row with
#' \code{cindex = NA} and a message in \code{error_log}, and the loop
#' continues. A failure of the deployment fit returns \code{deployment = NULL}
#' with a warning.
#'
#' @param object A \code{PrognosiX} object or \code{TaskSurv}.
#' @param learner_ids Character vector of mlr3 learner IDs. If \code{NULL},
#'   all usable learners returned by \code{surv_list_learners(only_usable = FALSE)}.
#' @param fs_methods Character vector passed to Step 1. Default:
#'   \code{c("uni_cox", "lasso")}.
#' @param fixed_top_n Integer; pre-registered Top-N. Default \code{10L}.
#' @param outer_folds,outer_repeats Integers controlling the outer resampling.
#' @param inner_folds,inner_repeats Integers controlling resampling inside
#'   Step 2 and Step 4.
#' @param fs_p_threshold Numeric; Step 1 p-value cutoff.
#' @param fs_freq_cutoff Integer; Step 1 vote cutoff. Default \code{1L}
#'   (union of the two selectors).
#' @param stability_reps,stability_cutoff Parameters for the stability selector.
#' @param tuning_budget Integer; random-search budget per fold.
#' @param tune Logical; enable tuning. Default \code{TRUE}.
#' @param tune_repeats Integer; CV repeats inside the tuner.
#' @param tie_margin,simple_order Used by the algorithm-selection decision rule.
#' @param stratum Logical; stratify outer folds on the event indicator.
#' @param seed Integer; outer seed. Folds use \code{seed + k}; the deployment
#'   fit uses \code{seed + 99999L}.
#' @param verbose Logical; print progress.
#'
#' @return An object of class \code{surv_nested_cv_strategy} — a list with:
#'   \itemize{
#'     \item \code{summary}: data frame with \code{mean_cindex},
#'       \code{sd_cindex}, \code{min_cindex}, \code{max_cindex},
#'       \code{n_folds_used}, \code{n_folds_total};
#'     \item \code{outer_results}: per-fold learner, feature count,
#'       test C-index, tuned hyperparameters;
#'     \item \code{feature_frequency}: selection frequency per feature;
#'     \item \code{learner_frequency}: selection frequency per learner;
#'     \item \code{error_log}: fold-level error messages;
#'     \item \code{deployment}: result of \code{.surv_fit_pipeline} on the
#'       full development set (\code{NULL} on failure).
#'   }
#'
#' @seealso
#'   \code{\link{surv_plot_nested_strategy}},
#'   \code{\link{surv_nested_cv_evaluation}}
#'
#' @examples
#' \dontrun{
#' nested <- surv_nested_cv_strategy(
#'   object = prog_dev, learner_ids = cand_ids,
#'   fs_methods = c("uni_cox", "lasso"), fixed_top_n = 10L,
#'   outer_folds = 5L, inner_folds = 5L, tuning_budget = 25L,
#'   tune = TRUE, stratum = TRUE, seed = 2026L)
#' print(nested$summary)
#' }
#' @export
surv_nested_cv_strategy <- function(
    object, learner_ids = NULL,
    fs_methods = c("uni_cox", "lasso"),
    fixed_top_n = 10L,
    outer_folds = 5L, outer_repeats = 1L,
    inner_folds = 5L, inner_repeats = 1L,
    fs_p_threshold = 0.05, fs_freq_cutoff = 1L,
    stability_reps = 30L, stability_cutoff = 0.60,
    tuning_budget = 25L, tune = TRUE, tune_repeats = 1L,
    tie_margin = 0.005,
    simple_order = c("surv.coxph","surv.glmnet","surv.mboost",
                     "surv.rfsrc","surv.ranger","surv.aorsf"),
    stratum = TRUE, seed = 2026L, verbose = TRUE) {
  
  .require_pkgs(c("mlr3","mlr3proba","mlr3tuning","mlr3tuningspaces","paradox"))
  .check_prognosis_packages()
  
  if (!is.numeric(fixed_top_n) || fixed_top_n < 2L)
    stop("fixed_top_n must be >= 2.")
  if (!is.numeric(outer_folds) || outer_folds < 2L)
    stop("outer_folds must be >= 2.")
  
  set.seed(seed)
  task <- surv_extract_task(object)
  tn <- task$target_names; ev <- tn[2L]
  
  # Learner pool
  if (is.null(learner_ids)) {
    reg <- surv_list_learners(only_usable = FALSE)
    reg$considered <- reg$status == "OK" & reg$tier == "full" &
      !reg$id %in% c("surv.kaplan","surv.nelson","surv.bart")
    if (all(c("surv.mboost","surv.gamboost") %in% reg$id[reg$considered]))
      reg$considered[reg$id == "surv.gamboost"] <- FALSE
    learner_ids <- reg$id[reg$considered]
  }
  if (!length(learner_ids)) stop("No learner IDs supplied or found.")
  
  # Outer resampling on a clone so the caller's task is not mutated
  task_outer <- task$clone(deep = TRUE)
  if (stratum) task_outer$set_col_roles(ev, add_to = "stratum")
  outer_rsmp <- mlr3::rsmp("repeated_cv", folds = outer_folds,
                           repeats = outer_repeats)
  outer_rsmp$instantiate(task_outer)
  
  if (verbose) message(sprintf(
    "[Nested CV] learners=%d | fs=%s | outer=%dx%d | inner=%dx%d | top_n=%d | tune=%s",
    length(learner_ids), paste(fs_methods, collapse = "+"),
    outer_folds, outer_repeats, inner_folds, inner_repeats,
    fixed_top_n, tune))
  
  rows <- list(); err <- data.frame(fold = integer(), msg = character(),
                                    stringsAsFactors = FALSE)
  
  for (k in seq_len(outer_rsmp$iters)) {
    tr <- task$clone(deep = TRUE)$filter(outer_rsmp$train_set(k))
    te <- task$clone(deep = TRUE)$filter(outer_rsmp$test_set(k))
    te_ev <- sum(as.data.frame(te$data())[[ev]] == 1L)
    
    fit_k <- tryCatch(
      .surv_fit_pipeline(tr, learner_ids, fs_methods, fixed_top_n,
                         fs_p_threshold, fs_freq_cutoff, stability_reps,
                         stability_cutoff, tuning_budget, tune, tune_repeats,
                         tie_margin, simple_order, inner_folds, inner_repeats,
                         seed + k),
      error = function(e) {
        err <<- rbind(err, data.frame(fold = k, msg = conditionMessage(e),
                                      stringsAsFactors = FALSE))
        NULL })
    
    if (is.null(fit_k)) {
      r <- data.frame(fold = k, n_train = tr$nrow, n_test = te$nrow,
                      n_events_test = te_ev, learner = NA_character_,
                      n_features = NA_integer_, cindex = NA_real_,
                      best_params = NA_character_, stringsAsFactors = FALSE)
      r$features <- I(list(character(0))); rows[[k]] <- r; next
    }
    
    te_sub <- te$clone(deep = TRUE)$select(fit_k$features)
    cidx_k <- tryCatch(
      surv_evaluate_model(fit_k$learner, te_sub,
                          measures = list(mlr3::msr("surv.cindex")))$surv.cindex,
      error = function(e) NA_real_)
    
    if (verbose) message(sprintf(
      "[outer %2d/%2d] %s | %d feats | best: %s | test C=%.4f",
      k, outer_rsmp$iters, fit_k$learner_id, length(fit_k$features),
      paste(names(fit_k$best_params), "=", unlist(fit_k$best_params),
            collapse = ", "), cidx_k))
    
    r <- data.frame(
      fold = k, n_train = tr$nrow, n_test = te$nrow,
      n_events_test = te_ev, learner = fit_k$learner_id,
      n_features = length(fit_k$features), cindex = cidx_k,
      best_params = paste(names(fit_k$best_params), "=",
                          unlist(fit_k$best_params), collapse = ";"),
      stringsAsFactors = FALSE)
    r$features <- I(list(fit_k$features))
    rows[[k]] <- r
  }
  
  outer_df <- do.call(rbind, rows)
  vc <- outer_df$cindex[!is.na(outer_df$cindex)]
  
  summary_df <- data.frame(
    mean_cindex   = if (length(vc)) mean(vc) else NA_real_,
    sd_cindex     = if (length(vc) > 1L) sd(vc) else NA_real_,
    min_cindex    = if (length(vc)) min(vc) else NA_real_,
    max_cindex    = if (length(vc)) max(vc) else NA_real_,
    n_folds_used  = length(vc),
    n_folds_total = outer_rsmp$iters,
    stringsAsFactors = FALSE)
  
  fa <- unlist(outer_df$features)
  fa <- fa[!is.na(fa) & nzchar(fa)]
  feat_freq <- if (length(fa)) {
    t <- sort(table(fa), decreasing = TRUE)
    data.frame(feature = names(t),
               freq    = as.numeric(t) / max(1L, length(vc)),
               stringsAsFactors = FALSE)
  } else data.frame(feature = character(0), freq = numeric(0),
                    stringsAsFactors = FALSE)
  
  la <- outer_df$learner[!is.na(outer_df$learner)]
  lrn_freq <- if (length(la)) {
    t <- sort(table(la), decreasing = TRUE)
    data.frame(learner = names(t),
               freq    = as.numeric(t) / length(la),
               stringsAsFactors = FALSE)
  } else data.frame(learner = character(0), freq = numeric(0),
                    stringsAsFactors = FALSE)
  
  # Deployment fit on the full development set
  if (verbose) message("[Nested CV] Fitting deployment model on the full development set...")
  dep <- tryCatch(
    .surv_fit_pipeline(task, learner_ids, fs_methods, fixed_top_n,
                       fs_p_threshold, fs_freq_cutoff, stability_reps,
                       stability_cutoff, tuning_budget, tune, tune_repeats,
                       tie_margin, simple_order, inner_folds, inner_repeats,
                       seed + 99999L),
    error = function(e) {
      warning("Deployment fit failed: ", conditionMessage(e), call. = FALSE)
      NULL })
  
  if (verbose) message(sprintf(
    "[Nested CV] Strategy = %.4f +/- %.4f over %d/%d folds.",
    summary_df$mean_cindex, summary_df$sd_cindex,
    summary_df$n_folds_used, summary_df$n_folds_total))
  
  structure(
    list(summary = summary_df, outer_results = outer_df,
         feature_frequency = feat_freq, learner_frequency = lrn_freq,
         error_log = err, deployment = dep),
    class = c("surv_nested_cv_strategy", "list"))
}

#' Run the Full Survival Modelling Strategy on One Task
#'
#' @description
#' Executes the pipeline in the order \strong{Step 1 -> Step 3 -> Step 2 ->
#' Step 4} on a single \code{TaskSurv}. This ordering follows the standard
#' nested-CV principle that \emph{every} model-selection decision must be made
#' on the same feature set that the final model will use:
#' \enumerate{
#'   \item \strong{Step 1} screens all features (uni_cox + lasso by default)
#'         to a candidate set;
#'   \item \strong{Step 3} ranks candidates by univariable Cox p-value and
#'         keeps the top \code{fixed_top_n};
#'   \item \strong{Step 2} benchmarks the learner pool \emph{on those top-N
#'         features}, so algorithm comparison happens on the same
#'         dimensionality as the final model;
#'   \item \strong{Step 4} tunes and fits the winning learner on the top-N
#'         features.
#' }
#' Placing the benchmark \emph{after} the top-N step avoids the inconsistency
#' that arises when a learner is ranked on a wide candidate set but deployed
#' on a narrower final set: the learner that wins on 20 features is not
#' necessarily the learner that wins on 10. Every analytical step delegates
#' to an exported \code{icare} function; this wrapper only sequences them.
#'
#' @details
#' \strong{Step 1} calls \code{\link{surv_feature_selection_multi}} with the
#' requested selectors (default: \code{uni_cox + lasso}). If the vote returns
#' fewer than two candidates, the function falls back to the ranked
#' \code{support_frequency}; if that also fails it raises an error, which the
#' caller catches and records in its error log.
#'
#' \strong{Step 2} reuses \code{\link{surv_filter_features_clinical}} as a
#' \emph{ranking engine} by passing \code{p_threshold = 1.01} (a value above
#' 1, so nothing is filtered out). The full univariable-Cox table is returned
#' in \code{top_n_result} for auditing, and the first \code{fixed_top_n}
#' variables by ascending p-value are kept. If the ranking table is empty or
#' unusable, the function falls back to the first \code{fixed_top_n}
#' candidates and records the reason in \code{step3_fallback}. No silent
#' fallback.
#'
#' \strong{Step 3} calls \code{\link{surv_benchmark_learners}} +
#' \code{\link{surv_summarize_benchmark}} \emph{on the top-N feature set}.
#' Folds are stratified on the event indicator when possible. The decision
#' rule uses a pre-declared \code{tie_margin} and a \code{simple_order} that
#' prefers the simpler model when several learners are within the margin.
#'
#' \strong{Step 4} calls \code{\link{surv_train_and_tune}}, which performs
#' random-search tuning then refits the learner on the top-N task. When
#' \code{tune = FALSE}, the learner is built with
#' \code{\link{surv_get_learner}} and trained with default hyperparameters.
#'
#' @param task A \code{TaskSurv} (already restricted to the training rows).
#' @param learner_ids Character vector of mlr3 learner IDs.
#' @param fs_methods Character vector of selector names passed to
#'   \code{surv_feature_selection_multi()}. Default: \code{c("uni_cox","lasso")}.
#' @param fixed_top_n Integer; number of features kept after Step 3. All
#'   subsequent steps (benchmark, tuning) operate on exactly these features.
#' @param fs_p_threshold Numeric; p-value cutoff in Step 1.
#' @param fs_freq_cutoff Integer; how many selectors must agree in Step 1.
#' @param stability_reps Integer; subsample repeats for the stability selector.
#' @param stability_cutoff Numeric; stability threshold.
#' @param tuning_budget Integer; number of random-search evaluations in Step 4.
#' @param tune Logical; if \code{FALSE}, skip hyperparameter search.
#' @param tune_repeats Integer; CV repeats inside the tuner.
#' @param tie_margin Numeric; learners within this margin of the best CV
#'   C-index are considered tied.
#' @param simple_order Character; order of preference when breaking ties.
#' @param inner_folds,inner_repeats Integers; resampling used inside Step 2.
#' @param seed Integer; per-call seed.
#'
#' @return A list with elements:
#'   \itemize{
#'     \item \code{learner}: the fitted mlr3 learner;
#'     \item \code{learner_id}: the selected learner ID;
#'     \item \code{features}: the final feature vector (= top-N from Step 3);
#'     \item \code{best_params}: tuned hyperparameters (empty when
#'       \code{tune = FALSE});
#'     \item \code{cv_performance}: the tuner objective (optimistic);
#'     \item \code{candidate_set}: output of Step 1 (pre-ranking);
#'     \item \code{bench_summary}: leaderboard from Step 2, computed on the
#'       \emph{top-N} features, not on the wider candidate set;
#'     \item \code{top_n_result}: full univariable-Cox ranking table from
#'       Step 3 (restricted to the candidate set), ordered by ascending p-value;
#'     \item \code{step3_fallback}: \code{NA} when Step 3 ran normally, or a
#'       character string describing why the fallback path was used.
#'   }
#' @keywords internal
.surv_fit_pipeline <- function(task, learner_ids,
                               fs_methods = c("uni_cox", "lasso"),
                               fixed_top_n, fs_p_threshold, fs_freq_cutoff,
                               stability_reps, stability_cutoff,
                               tuning_budget, tune, tune_repeats,
                               tie_margin, simple_order,
                               inner_folds, inner_repeats, seed) {
  
  # ---- Input validation ---------------------------------------------------
  if (!inherits(task, "TaskSurv"))
    stop(".surv_fit_pipeline: 'task' must be a TaskSurv")
  if (!length(learner_ids))
    stop(".surv_fit_pipeline: 'learner_ids' is empty")
  set.seed(seed)
  tn <- task$target_names
  ev <- tn[2L]
  
  # ======================================================================
  # Step 1: feature screening (wide candidate set)
  # ----------------------------------------------------------------------
  # PURPOSE: reduce all features to a manageable candidate set using the
  #          requested selectors (default: uni_cox + lasso).
  # OUTPUT : cand = character vector of candidates (max 20), and
  #          fs   = full surv_feature_selection_multi() result.
  # ======================================================================
  fs <- tryCatch(
    surv_feature_selection_multi(
      object = task, methods = fs_methods,
      p_threshold = fs_p_threshold, p_adjust_method = "BH",
      top_ratio = min(0.5, max(0.05, 20 / length(task$feature_names))),
      combine = "freq", freq_cutoff = fs_freq_cutoff, use_boruta = FALSE,
      glmnet_lambda = "min", stability_reps = stability_reps,
      stability_cutoff = stability_cutoff, ntree = 300L, xgb_nrounds = 80L,
      seed = seed, verbose = FALSE),
    error = function(e) stop("Step 1 (feature screening) failed: ",
                             conditionMessage(e), call. = FALSE))
  
  cand <- intersect(fs$selected, task$feature_names)
  if (length(cand) < 2L && !is.null(fs$support_frequency)) {
    sf <- sort(fs$support_frequency, decreasing = TRUE, na.last = NA)
    cand <- intersect(names(sf), task$feature_names)
  }
  if (length(cand) < 2L)
    stop("Step 1 returned <2 candidates; cannot continue.", call. = FALSE)
  cand <- head(cand, 20L)
  
  # ======================================================================
  # Step 4: rank the candidate set by univariable Cox and keep the top-N
  # ----------------------------------------------------------------------
  # PURPOSE
  #   Reduce the wide candidate set from Step 1 to exactly `fixed_top_n`
  #   features, so that Step 2 (algorithm benchmark) and Step 4 (tuning)
  #   operate on the SAME feature set the deployed model will use.
  #
  # WHY THIS FUNCTION
  #   surv_filter_features_clinical() is the only icare function that
  #   exposes per-feature univariable Cox statistics as a table. We pass
  #   p_threshold = 1.01 (a value > 1) so that NOTHING is filtered out;
  #   we only use its $table output as a ranking key. This is a deliberate
  #   reuse of the function, documented here so future readers do not
  #   mistake it for a real p-value filter.
  #
  # OUTPUT
  #   top_n_result = full ranking table (variable, p, HR, CI) restricted
  #                  to the candidate set, ordered by ascending p-value.
  #   feats        = character vector of length min(fixed_top_n, nrow(table)).
  #   The full ranking table is returned to the caller so the run can be
  #   audited: "why was feature X included / excluded?"
  #
  # FALLBACK
  #   If the ranking table is empty or unusable (rare: all features have
  #   zero variance, or the function errors), we fall back to the first
  #   `fixed_top_n` candidates in Step 1 order, with an explicit warning
  #   recorded in `step3_fallback`. No silent fallback.
  # ======================================================================
  top_n_result   <- NULL
  feats          <- character(0)
  step3_fallback <- NA_character_
  
  uni <- tryCatch(
    surv_filter_features_clinical(object = task, p_threshold = 1.01,
                                  features = cand, include_clinical = FALSE),
    error = function(e) {
      step3_fallback <<- paste0("surv_filter_features_clinical() error: ",
                                conditionMessage(e))
      NULL })
  
  if (!is.null(uni) && is.data.frame(uni$table) && nrow(uni$table) > 0L) {
    pcol <- grep("^p$|^p_|^p\\.", names(uni$table), ignore.case = TRUE,
                 value = TRUE)[1L]
    vcol <- grep("var|feature|term|name", names(uni$table), ignore.case = TRUE,
                 value = TRUE)[1L]
    
    if (!is.na(vcol)) {
      ord <- if (!is.na(pcol))
        as.character(uni$table[[vcol]][order(uni$table[[pcol]])])
      else
        as.character(uni$table[[vcol]])
      ord <- intersect(ord, cand)                       # restrict to candidates
      
      top_n_result <- if (!is.na(pcol))
        uni$table[order(uni$table[[pcol]]), , drop = FALSE]
      else
        uni$table
      top_n_result <- top_n_result[
        as.character(top_n_result[[vcol]]) %in% cand, , drop = FALSE]
      
      feats <- head(ord, fixed_top_n)
    } else {
      step3_fallback <- "ranking table has no recognisable variable column"
    }
  } else if (is.na(step3_fallback)) {
    step3_fallback <- "ranking table is empty"
  }
  
  # Explicit fallback (recorded, never silent)
  if (length(feats) < 2L) {
    if (is.na(step3_fallback))
      step3_fallback <- sprintf(
        "Step 3 returned %d feature(s); falling back to first %d candidates.",
        length(feats), fixed_top_n)
    feats <- head(cand, fixed_top_n)
  }
  
  # ======================================================================
  # Step 3: learner benchmark ON the top-N feature set
  # ----------------------------------------------------------------------
  # PURPOSE: compare the learner pool on the exact feature set that will be
  #          used by the deployed model.
  # OUTPUT : bsum = leaderboard; learner_id = winning learner.
  # ======================================================================
  tb <- task$clone(deep = TRUE)$select(feats)
  if (!ev %in% tb$col_roles$stratum)
    tb$set_col_roles(ev, add_to = "stratum")
  
  bench <- tryCatch(
    surv_benchmark_learners(
      object = tb, learner_ids = learner_ids, tune = FALSE,
      resampling = mlr3::rsmp("repeated_cv", folds = inner_folds,
                              repeats = inner_repeats),
      measures = list(mlr3::msr("surv.cindex"))),
    error = function(e) stop("Step 2 (benchmark) failed: ",
                             conditionMessage(e), call. = FALSE))
  
  bsum <- surv_summarize_benchmark(bench)
  if (!is.data.frame(bsum) || nrow(bsum) == 0L)
    stop("Step 2 produced an empty leaderboard.", call. = FALSE)
  if (!all(c("learner", "cv_score") %in% names(bsum)))
    stop("Step 2 leaderboard lacks required columns.", call. = FALSE)
  
  best <- bsum$cv_score[1L]
  tied <- bsum$learner[!is.na(bsum$cv_score) & bsum$cv_score >= best - tie_margin]
  if (!length(tied)) tied <- bsum$learner[1L]
  rk <- match(tied, simple_order); rk[is.na(rk)] <- length(simple_order) + 1L
  learner_id <- tied[which.min(rk)]
  
  # ======================================================================
  # Step 4: tuning + final fit on the same top-N feature set
  # ----------------------------------------------------------------------
  # PURPOSE: tune the winning learner on the top-N features, then refit on
  #          the full supplied task (this is the deployment fit when the
  #          caller passes the full development task).
  # OUTPUT : learner = fitted mlr3 learner; best_params = tuned values.
  # ======================================================================
  sub <- task$clone(deep = TRUE)$select(feats)
  if (isTRUE(tune)) {
    tuned <- tryCatch(
      surv_train_and_tune(object = sub, learner_id = learner_id,
                          tuning_budget = tuning_budget,
                          seed = seed, repeats = tune_repeats),
      error = function(e) stop("Step 4 (tuning) failed: ",
                               conditionMessage(e), call. = FALSE))
  } else {
    lrn <- surv_get_learner(learner_id, sub)
    lrn$train(sub)
    tuned <- list(learner = lrn, best_params = list(),
                  cv_performance = NA_real_, tuning_result = NULL)
  }
  
  # ======================================================================
  # Return
  # ======================================================================
  list(learner         = tuned$learner,
       learner_id      = learner_id,
       features        = feats,
       best_params     = tuned$best_params,
       cv_performance  = tuned$cv_performance,
       candidate_set   = cand,
       bench_summary   = bsum,
       top_n_result    = top_n_result,   # Step 3 full ranking table
       step3_fallback  = step3_fallback) # NA if Step 3 succeeded normally
}

#' Visualize a Nested Cross-Validation Strategy Result
#'
#' @description
#' Produces four panels that diagnose whether the modelling strategy is
#' stable across outer folds:
#' \itemize{
#'   \item \strong{A}: per-fold test C-index, coloured by the learner chosen
#'     in that fold;
#'   \item \strong{B}: learner selection frequency;
#'   \item \strong{C}: feature selection frequency (top features);
#'   \item \strong{D}: C-index vs number of features.
#' }
#' When \code{patchwork} is installed, a 2x2 combination with an annotated
#' subtitle is also returned.
#'
#' @details
#' Fold-level failures are shown as \code{learner = "failed"}. The dashed
#' horizontal line in panels A and D marks C-index = 0.5 (no discrimination).
#'
#' @param x An object returned by \code{\link{surv_nested_cv_strategy}}.
#' @param top_features Integer; how many features to show in panel C.
#' @param palette Name of an \pkg{hcl.colors} palette for learner colours.
#' @param title Overall title for the combined panel.
#'
#' @return A list with elements \code{A}, \code{B}, \code{C}, \code{D}
#'   (single \code{ggplot} objects) and, when \pkg{patchwork} is installed,
#'   \code{combined} (a \code{patchwork} object).
#' @export
surv_plot_nested_strategy <- function(x,
                                      top_features = 15L,
                                      palette      = "Dark 3",
                                      title        = "Nested CV: strategy stability") {
  if (!inherits(x, "surv_nested_cv_strategy"))
    stop("Input must be a surv_nested_cv_strategy object.")
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is required.")
  has_pw <- requireNamespace("patchwork", quietly = TRUE)
  
  outer <- x$outer_results
  if (!is.data.frame(outer) || !nrow(outer))
    stop("outer_results is empty.")
  outer$fold <- factor(outer$fold, levels = outer$fold)
  outer$learner[is.na(outer$learner)] <- "failed"
  
  lrn_levels <- unique(outer$learner)
  lrn_colors <- stats::setNames(
    grDevices::hcl.colors(max(1L, length(lrn_levels)), palette), lrn_levels)
  
  # Panel A: C-index per fold, coloured by learner
  pA <- ggplot2::ggplot(outer, ggplot2::aes(x = fold, y = cindex, group = 1)) +
    ggplot2::geom_hline(yintercept = 0.5, lty = "dashed", colour = "grey50") +
    ggplot2::geom_line(colour = "grey60", na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(colour = learner), size = 3, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = lrn_colors) +
    ggplot2::labs(title = "A. Per-fold strategy C-index",
                  x = "Outer fold", y = "C-index", colour = "Learner") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
  
  # Panel B: learner selection frequency
  lf <- x$learner_frequency
  pB <- if (is.data.frame(lf) && nrow(lf))
    ggplot2::ggplot(lf, ggplot2::aes(x = reorder(learner, freq), y = freq)) +
    ggplot2::geom_col(fill = "#377eb8", width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", freq)),
                       hjust = -0.15, size = 3, colour = "grey20") +
    ggplot2::coord_flip() +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(title = "B. Learner selection frequency",
                  x = NULL, y = "Frequency") +
    ggplot2::theme_bw(base_size = 11)
  else ggplot2::ggplot() + ggplot2::theme_void() +
    ggplot2::labs(title = "B. (no learners recorded)")
  
  # Panel C: feature selection frequency (top N)
  ff <- x$feature_frequency
  if (is.data.frame(ff) && nrow(ff))
    ff <- head(ff[order(-ff$freq), , drop = FALSE], top_features)
  pC <- if (is.data.frame(ff) && nrow(ff))
    ggplot2::ggplot(ff, ggplot2::aes(x = reorder(feature, freq), y = freq)) +
    ggplot2::geom_col(fill = "#4daf4a", width = 0.7) +
    ggplot2::coord_flip() +
    ggplot2::scale_y_continuous(limits = c(0, 1),
                                expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(title = sprintf("C. Top %d feature frequencies", nrow(ff)),
                  x = NULL, y = "Frequency") +
    ggplot2::theme_bw(base_size = 11)
  else ggplot2::ggplot() + ggplot2::theme_void() +
    ggplot2::labs(title = "C. (no features recorded)")
  
  # Panel D: C-index vs n_features
  pD <- ggplot2::ggplot(outer, ggplot2::aes(x = n_features, y = cindex,
                                            colour = learner)) +
    ggplot2::geom_hline(yintercept = 0.5, lty = "dashed", colour = "grey50") +
    ggplot2::geom_point(size = 3, alpha = 0.85, na.rm = TRUE) +
    ggplot2::scale_colour_manual(values = lrn_colors) +
    ggplot2::labs(title = "D. C-index vs number of selected features",
                  x = "Number of selected features", y = "C-index",
                  colour = "Learner") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom")
  
  plots <- list(A = pA, B = pB, C = pC, D = pD)
  
  if (has_pw) {
    lc <- table(outer$learner)
    lc_s <- paste(sprintf("%s=%d", names(lc), as.integer(lc)), collapse = ", ")
    plots$combined <- (pA | pB) / (pC | pD) +
      patchwork::plot_annotation(
        title    = title,
        subtitle = sprintf(
          "mean C-index = %.3f \u00b1 %.3f over %d/%d folds | learner picks: %s",
          x$summary$mean_cindex, x$summary$sd_cindex,
          x$summary$n_folds_used, x$summary$n_folds_total, lc_s),
        caption  = "Dashed line = 0.5 (no discrimination). Each point = one outer fold.")
  }
  
  plots
}

