source(file.path("scripts", "00_setup", "utils_io.R"))
source(file.path("scripts", "00_setup", "utils_plot.R"))

config <- read_config()
set.seed(config$project$seed)

tables_dir <- path_from_config(config, "tables")
figures_dir <- path_from_config(config, "figures")
objects_dir <- path_from_config(config, "objects")
logs_dir <- path_from_config(config, "logs")
ensure_dir(tables_dir)
ensure_dir(figures_dir)
ensure_dir(objects_dir)
ensure_dir(logs_dir)

log_file <- file.path(logs_dir, "PPNS_modeling_log.txt")
if (file.exists(log_file)) file.remove(log_file)
warnings_seen <- character()

log_step <- function(x) log_message(x, log_file)
add_warning <- function(x) {
  warnings_seen <<- unique(c(warnings_seen, x))
  log_step(paste0("WARNING: ", x))
}

need_pkg <- function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  if (!ok) add_warning(paste("Package unavailable:", pkg))
  ok
}

read_required_csv <- function(file) {
  path <- file.path(tables_dir, file)
  if (!file.exists(path)) stop("Missing required input: ", file, call. = FALSE)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

read_optional_csv <- function(file) {
  path <- file.path(tables_dir, file)
  if (!file.exists(path)) {
    add_warning(paste("Missing optional input:", file))
    return(data.frame())
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

write_csv <- function(x, file) safe_write_csv(x, file.path(tables_dir, file))

read_expr <- function(file) {
  df <- read_required_csv(file)
  expr <- as.matrix(df[, -1, drop = FALSE])
  rownames(expr) <- toupper(trimws(as.character(df[[1]])))
  storage.mode(expr) <- "numeric"
  expr <- expr[!is.na(rownames(expr)) & nzchar(rownames(expr)), , drop = FALSE]
  if (any(duplicated(rownames(expr)))) {
    vars <- apply(expr, 1, stats::var, na.rm = TRUE)
    ord <- order(rownames(expr), -vars)
    expr <- expr[ord, , drop = FALSE]
    expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
  }
  expr
}

read_meta <- function(file) {
  meta <- read_required_csv(file)
  if (!"sample_id" %in% names(meta)) stop("Metadata lacks sample_id: ", file, call. = FALSE)
  if (!"group" %in% names(meta)) stop("Metadata lacks group: ", file, call. = FALSE)
  meta
}

align_expr_meta <- function(expr, meta, groups = c("Control", "PAH")) {
  meta <- meta[meta$group %in% groups, , drop = FALSE]
  common <- intersect(colnames(expr), meta$sample_id)
  expr <- expr[, common, drop = FALSE]
  meta <- meta[match(common, meta$sample_id), , drop = FALSE]
  meta$group <- factor(meta$group, levels = groups)
  list(expr = expr, meta = meta)
}

auc_value <- function(labels, score) {
  if (!need_pkg("pROC")) return(NA_real_)
  labels <- factor(labels, levels = c("Control", "PAH"))
  if (length(unique(labels[!is.na(score)])) < 2) return(NA_real_)
  roc <- pROC::roc(labels, as.numeric(score), levels = c("Control", "PAH"), direction = "<", quiet = TRUE)
  as.numeric(pROC::auc(roc))
}

save_roc_pdf <- function(labels, score, file, title) {
  if (!need_pkg("pROC")) return(NA_real_)
  labels <- factor(labels, levels = c("Control", "PAH"))
  if (length(unique(labels[!is.na(score)])) < 2) {
    save_placeholder_pdf(file.path(figures_dir, file), title, "ROC unavailable: one class only.")
    return(NA_real_)
  }
  roc <- pROC::roc(labels, as.numeric(score), levels = c("Control", "PAH"), direction = "<", quiet = TRUE)
  grDevices::pdf(file.path(figures_dir, file), width = 5, height = 5)
  plot(roc, main = paste0(title, " AUC=", round(as.numeric(pROC::auc(roc)), 3)), col = "#B83232", lwd = 2)
  graphics::abline(0, 1, lty = 2, col = "grey60")
  grDevices::dev.off()
  as.numeric(pROC::auc(roc))
}

save_placeholder_pdf <- function(path, title, message) {
  ensure_dir(dirname(path))
  grDevices::pdf(path, width = 7, height = 5)
  graphics::plot.new()
  graphics::text(0.5, 0.6, title, cex = 1.2, font = 2)
  graphics::text(0.5, 0.45, message, cex = 0.9)
  grDevices::dev.off()
}

make_stratified_folds <- function(y, k = 5) {
  y <- factor(y)
  folds <- integer(length(y))
  for (lev in levels(y)) {
    idx <- which(y == lev)
    idx <- sample(idx)
    folds[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  folds
}

scale_train <- function(x) {
  center <- colMeans(x, na.rm = TRUE)
  sd <- apply(x, 2, stats::sd, na.rm = TRUE)
  sd[is.na(sd) | sd == 0] <- 1
  list(x = sweep(sweep(x, 2, center, "-"), 2, sd, "/"), center = center, sd = sd)
}

apply_scale <- function(x, center, sd) sweep(sweep(x, 2, center, "-"), 2, sd, "/")

cv_auc_glm <- function(x, y, folds) {
  pred <- rep(NA_real_, length(y))
  for (fold in sort(unique(folds))) {
    tr <- folds != fold
    te <- folds == fold
    sc <- scale_train(x[tr, , drop = FALSE])
    tr_df <- data.frame(y = y[tr], sc$x, check.names = TRUE)
    te_df <- data.frame(apply_scale(x[te, , drop = FALSE], sc$center, sc$sd), check.names = TRUE)
    fit <- stats::glm(y ~ ., data = tr_df, family = stats::binomial())
    pred[te] <- stats::predict(fit, newdata = te_df, type = "response")
  }
  auc_value(ifelse(y == 1, "PAH", "Control"), pred)
}

log_step("Starting PPNS modeling from reviewed bulk candidates only.")
log_step("Only the reviewed modeling step is run in this script.")

reviewed <- read_required_csv("bulk_candidate_gene_pool_prePPNS_reviewed.csv")
deg <- read_required_csv("GSE117261_DEG_all.csv")
wgcna_hubs <- read_optional_csv("GSE117261_WGCNA_hub_genes.csv")
val_dir <- read_optional_csv("bulk_validation_direction_consistency.csv")

expr_train <- read_expr("GSE117261_expression_clean.csv")
meta_train <- read_meta("GSE117261_bulk_metadata_clean.csv")
aligned <- align_expr_meta(expr_train, meta_train, c("Control", "PAH"))
expr_train <- aligned$expr
meta_train <- aligned$meta

reviewed$gene <- toupper(trimws(reviewed$gene))
recommended <- reviewed[reviewed$recommended_for_PPNS == TRUE, , drop = FALSE]
recommended$high_priority_for_model <- (
  (recommended$source_discovery_DEG & recommended$source_validation_consistent) |
    (recommended$source_discovery_DEG & recommended$source_WGCNA_key_module) |
    (recommended$source_WGCNA_key_module & recommended$source_pathway) |
    recommended$primary_evidence_count >= 2 |
    recommended$support_level %in% c("high", "medium")
)
input <- recommended[recommended$high_priority_for_model == TRUE, , drop = FALSE]
if (nrow(input) > 250) {
  input$sort_abs_logFC <- abs(input$logFC_discovery)
  input <- input[order(input$FDR_discovery, -input$sort_abs_logFC, -input$validation_support_count,
    -as.integer(input$source_WGCNA_key_module), as.integer(input$caution_flag), input$gene), , drop = FALSE]
  input <- head(input, 250)
} else if (nrow(input) < 30) {
  extra <- recommended[!recommended$gene %in% input$gene, , drop = FALSE]
  extra$sort_abs_logFC <- abs(extra$logFC_discovery)
  extra <- extra[order(extra$FDR_discovery, -extra$sort_abs_logFC, -extra$validation_support_count,
    -as.integer(extra$source_WGCNA_key_module), as.integer(extra$caution_flag), extra$gene), , drop = FALSE]
  input <- rbind(input, head(extra, max(0, 30 - nrow(input))))
}
input <- input[input$gene %in% rownames(expr_train), , drop = FALSE]
input$model_input_priority <- seq_len(nrow(input))
model_input <- input[, c("gene", "recommended_for_PPNS", "high_priority_for_model", "caution_flag", "caution_reason",
  "source_discovery_DEG", "source_WGCNA_key_module", "source_pathway", "source_validation_consistent",
  "logFC_discovery", "FDR_discovery", "validation_support_count", "model_input_priority")]
write_csv(model_input, "PPNS_model_input_genes.csv")

if (nrow(model_input) < 5) stop("Too few model input genes after intersection with GSE117261.", call. = FALSE)
log_step(paste("Model input genes:", nrow(model_input)))

x <- t(expr_train[model_input$gene, meta_train$sample_id, drop = FALSE])
y <- ifelse(meta_train$group == "PAH", 1, 0)
folds <- make_stratified_folds(y, k = min(5, min(table(meta_train$group))))

selected <- list()
perf <- list()

if (need_pkg("glmnet")) {
  sc <- scale_train(x)
  cvfit <- glmnet::cv.glmnet(sc$x, y, family = "binomial", alpha = 1, nfolds = max(folds),
    foldid = folds, type.measure = "auc", standardize = FALSE)
  fit <- glmnet::glmnet(sc$x, y, family = "binomial", alpha = 1, standardize = FALSE)
  get_lasso <- function(s) {
    co <- as.matrix(stats::coef(cvfit, s = s))
    out <- data.frame(gene = rownames(co), coefficient = as.numeric(co[, 1]), stringsAsFactors = FALSE)
    out <- out[out$gene != "(Intercept)" & out$coefficient != 0, , drop = FALSE]
    out[order(-abs(out$coefficient)), , drop = FALSE]
  }
  lasso_min <- get_lasso("lambda.min")
  lasso_1se <- get_lasso("lambda.1se")
  if (nrow(lasso_1se) == 0) lasso_1se <- lasso_min
  write_csv(lasso_min, "PPNS_LASSO_lambda_min_genes.csv")
  write_csv(lasso_1se, "PPNS_LASSO_lambda_1se_genes.csv")
  selected$LASSO <- lasso_1se$gene
  pred <- as.numeric(stats::predict(cvfit, newx = sc$x, s = "lambda.1se", type = "response"))
  perf$LASSO <- data.frame(method = "LASSO", training_AUC = auc_value(meta_train$group, pred), CV_AUC = max(cvfit$cvm, na.rm = TRUE))
  safe_write_rds(list(cvfit = cvfit, fit = fit, scale = sc), file.path(objects_dir, "PPNS_LASSO_model.rds"))
  grDevices::pdf(file.path(figures_dir, "PPNS_LASSO_cv_curve.pdf"), width = 6, height = 5)
  plot(cvfit)
  grDevices::dev.off()
}

if (need_pkg("randomForest")) {
  rf <- randomForest::randomForest(x = x, y = factor(meta_train$group), ntree = config$ppns_model$rf_ntree_small_n,
    importance = TRUE)
  imp <- data.frame(gene = rownames(randomForest::importance(rf)), randomForest::importance(rf), check.names = FALSE)
  rank_col <- if ("MeanDecreaseGini" %in% names(imp)) "MeanDecreaseGini" else tail(names(imp), 1)
  imp <- imp[order(-imp[[rank_col]]), , drop = FALSE]
  write_csv(head(imp, 30), "PPNS_RF_top30_genes.csv")
  selected$RF <- head(imp$gene, 30)
  pred <- as.numeric(stats::predict(rf, x, type = "prob")[, "PAH"])
  perf$RF <- data.frame(method = "RF", training_AUC = auc_value(meta_train$group, pred), CV_AUC = NA_real_)
  safe_write_rds(rf, file.path(objects_dir, "PPNS_RF_model.rds"))
  p <- ggplot2::ggplot(head(imp, 25), ggplot2::aes(x = stats::reorder(gene, .data[[rank_col]]), y = .data[[rank_col]])) +
    ggplot2::geom_col(fill = "#2B6CB0") + ggplot2::coord_flip() +
    ggplot2::labs(title = "Random Forest importance", x = NULL, y = rank_col) + theme_publication()
  save_ggplot(p, file.path(figures_dir, "PPNS_RF_importance.pdf"), 7, 5)
}

if (need_pkg("e1071")) {
  sizes <- unique(pmin(c(5, 10, 15, 20, 30, 50, 100, ncol(x)), ncol(x)))
  rank_genes <- colnames(x)
  curve <- data.frame(size = integer(), CV_AUC = numeric())
  current <- rank_genes
  while (length(current) >= min(sizes)) {
    sc <- scale_train(x[, current, drop = FALSE])
    svm <- e1071::svm(sc$x, factor(y), kernel = "linear", probability = TRUE, scale = FALSE)
    w <- drop(t(svm$coefs) %*% svm$SV)
    names(w) <- current
    if (length(current) %in% sizes) {
      curve <- rbind(curve, data.frame(size = length(current), CV_AUC = cv_auc_glm(x[, current, drop = FALSE], y, folds)))
    }
    if (length(current) <= 5) break
    keep_n <- max(5, ceiling(length(current) * 0.8))
    current <- names(sort(abs(w), decreasing = TRUE))[seq_len(keep_n)]
  }
  best_size <- curve$size[which.max(curve$CV_AUC)]
  best_genes <- head(current, min(best_size, length(current)))
  write_csv(data.frame(gene = best_genes, SVM_RFE_rank = seq_along(best_genes)), "PPNS_SVM_RFE_best_genes.csv")
  write_csv(curve[order(curve$size), ], "PPNS_SVM_RFE_curve.csv")
  selected$SVM_RFE <- best_genes
  perf$SVM_RFE <- data.frame(method = "SVM_RFE", training_AUC = NA_real_, CV_AUC = max(curve$CV_AUC, na.rm = TRUE))
  p <- ggplot2::ggplot(curve, ggplot2::aes(size, CV_AUC)) + ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::labs(title = "SVM-RFE internal CV", x = "Number of genes", y = "CV AUC") + theme_publication()
  save_ggplot(p, file.path(figures_dir, "PPNS_SVM_RFE_curve.pdf"), 6, 5)
}

if (need_pkg("xgboost")) {
  dtrain <- xgboost::xgb.DMatrix(data = as.matrix(x), label = y)
  params <- list(objective = "binary:logistic", eval_metric = "auc", max_depth = 2, eta = 0.05,
    subsample = 0.8, colsample_bytree = 0.8)
  xcv <- xgboost::xgb.cv(params = params, data = dtrain, nrounds = 150, nfold = max(folds),
    prediction = TRUE, verbose = 0, early_stopping_rounds = 15)
  best_iter <- xcv$best_iteration
  if (is.null(best_iter) || length(best_iter) == 0 || is.na(best_iter)) {
    best_iter <- which.max(xcv$evaluation_log$test_auc_mean)
  }
  if (length(best_iter) == 0 || is.na(best_iter) || best_iter < 1) best_iter <- 50
  xgb <- xgboost::xgb.train(params = params, data = dtrain, nrounds = best_iter, verbose = 0)
  imp <- xgboost::xgb.importance(model = xgb, feature_names = colnames(x))
  imp$gene <- imp$Feature
  write_csv(head(imp, 30), "PPNS_XGBoost_top30_genes.csv")
  selected$XGBoost <- head(imp$gene, 30)
  pred <- stats::predict(xgb, dtrain)
  cv_auc <- tail(xcv$evaluation_log$test_auc_mean, 1)
  perf$XGBoost <- data.frame(method = "XGBoost", training_AUC = auc_value(meta_train$group, pred), CV_AUC = cv_auc)
  safe_write_rds(list(model = xgb, cv = xcv), file.path(objects_dir, "PPNS_XGBoost_model.rds"))
  p <- ggplot2::ggplot(head(imp, 25), ggplot2::aes(x = stats::reorder(gene, Gain), y = Gain)) +
    ggplot2::geom_col(fill = "#B83232") + ggplot2::coord_flip() +
    ggplot2::labs(title = "XGBoost importance", x = NULL, y = "Gain") + theme_publication()
  save_ggplot(p, file.path(figures_dir, "PPNS_XGBoost_importance.pdf"), 7, 5)
  shap <- tryCatch({
    contrib <- stats::predict(xgb, dtrain, predcontrib = TRUE)
    baseline_cols <- trimws(toupper(colnames(contrib))) %in% c("BIAS", "INTERCEPT", "(INTERCEPT)")
    contrib <- contrib[, !baseline_cols, drop = FALSE]
    data.frame(gene = colnames(contrib), mean_abs_SHAP = colMeans(abs(contrib)), stringsAsFactors = FALSE)
  }, error = function(e) {
    add_warning(paste("XGBoost SHAP contribution failed; using feature importance fallback:", e$message))
    data.frame(gene = imp$gene, mean_abs_SHAP = imp$Gain)
  })
  shap <- shap[!trimws(toupper(shap$gene)) %in% c("BIAS", "INTERCEPT", "(INTERCEPT)"), , drop = FALSE]
  shap <- shap[order(-shap$mean_abs_SHAP), , drop = FALSE]
  write_csv(shap, "PPNS_XGBoost_SHAP_values.csv")
  p2 <- ggplot2::ggplot(head(shap, 25), ggplot2::aes(x = stats::reorder(gene, mean_abs_SHAP), y = mean_abs_SHAP)) +
    ggplot2::geom_col(fill = "#805AD5") + ggplot2::coord_flip() +
    ggplot2::labs(title = "XGBoost SHAP/feature contribution", x = NULL, y = "Mean absolute contribution") + theme_publication()
  save_ggplot(p2, file.path(figures_dir, "PPNS_XGBoost_SHAP.pdf"), 7, 5)
}

if (need_pkg("Boruta")) {
  bor_df <- data.frame(group = factor(meta_train$group), x, check.names = FALSE)
  bor <- Boruta::Boruta(group ~ ., data = bor_df, maxRuns = 80, doTrace = 0)
  bor_fixed <- Boruta::TentativeRoughFix(bor)
  stats_bor <- Boruta::attStats(bor_fixed)
  stats_bor$gene <- rownames(stats_bor)
  confirmed <- stats_bor[stats_bor$decision == "Confirmed", , drop = FALSE]
  confirmed <- confirmed[order(-confirmed$meanImp), , drop = FALSE]
  write_csv(confirmed, "PPNS_Boruta_confirmed_genes.csv")
  selected$Boruta <- confirmed$gene
  perf$Boruta <- data.frame(method = "Boruta", training_AUC = NA_real_, CV_AUC = NA_real_)
  safe_write_rds(bor_fixed, file.path(objects_dir, "PPNS_Boruta_model.rds"))
  plot_df <- head(stats_bor[order(-stats_bor$meanImp), ], 30)
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = stats::reorder(gene, meanImp), y = meanImp, fill = decision)) +
    ggplot2::geom_col() + ggplot2::coord_flip() +
    ggplot2::labs(title = "Boruta importance", x = NULL, y = "Mean importance") + theme_publication()
  save_ggplot(p, file.path(figures_dir, "PPNS_Boruta_importance.pdf"), 7, 5)
}

selection_long <- do.call(rbind, lapply(names(selected), function(m) {
  data.frame(gene = unique(selected[[m]]), method = m, stringsAsFactors = FALSE)
}))
selection_long <- unique(selection_long[!is.na(selection_long$gene) & nzchar(selection_long$gene), , drop = FALSE])
write_csv(selection_long, "PPNS_feature_selection_long.csv")

all_selected <- sort(unique(selection_long$gene))
sig <- data.frame(gene = all_selected, stringsAsFactors = FALSE)
sig$selected_by_LASSO <- sig$gene %in% selected$LASSO
sig$selected_by_RF <- sig$gene %in% selected$RF
sig$selected_by_SVM_RFE <- sig$gene %in% selected$SVM_RFE
sig$selected_by_XGBoost <- sig$gene %in% selected$XGBoost
sig$selected_by_Boruta <- sig$gene %in% selected$Boruta
model_cols <- grep("^selected_by_", names(sig), value = TRUE)
sig$selected_model_count <- rowSums(sig[, model_cols, drop = FALSE])
sig <- merge(sig, reviewed, by = "gene", all.x = TRUE)
if (!"caution_flag" %in% names(sig)) sig$caution_flag <- FALSE
sig$caution_flag[is.na(sig$caution_flag)] <- FALSE
sig$caution_reason[is.na(sig$caution_reason)] <- ""
sig$coefficient_or_weight <- 0
if (exists("lasso_1se") && nrow(lasso_1se) > 0) {
  sig$coefficient_or_weight <- lasso_1se$coefficient[match(sig$gene, lasso_1se$gene)]
}
if (exists("imp") && "Gain" %in% names(imp)) {
  missing_weight <- is.na(sig$coefficient_or_weight) | sig$coefficient_or_weight == 0
  sig$coefficient_or_weight[missing_weight] <- imp$Gain[match(sig$gene[missing_weight], imp$gene)]
}
sig$coefficient_or_weight[is.na(sig$coefficient_or_weight)] <- sig$logFC_discovery[is.na(sig$coefficient_or_weight)]
sig$direction <- ifelse(sig$logFC_discovery >= 0, "up", "down")
sig$final_rule <- sig$selected_model_count >= 2 |
  (sig$selected_model_count >= 1 & sig$source_WGCNA_key_module & sig$source_validation_consistent) |
  (sig$selected_by_XGBoost & sig$FDR_discovery < 0.05)
final <- sig[sig$final_rule == TRUE, , drop = FALSE]
if (nrow(final) > 20) {
  final <- final[order(-final$selected_model_count, -final$validation_support_count,
    -as.integer(final$source_WGCNA_key_module), -abs(final$logFC_discovery),
    final$FDR_discovery, as.integer(final$caution_flag), final$gene), , drop = FALSE]
  final <- head(final, 20)
} else if (nrow(final) < 5) {
  relaxed <- sig[sig$selected_model_count >= 1 & sig$primary_evidence_count >= 2, , drop = FALSE]
  relaxed <- relaxed[order(-relaxed$selected_model_count, -relaxed$validation_support_count,
    -abs(relaxed$logFC_discovery), relaxed$FDR_discovery, relaxed$gene), , drop = FALSE]
  final <- head(unique(rbind(final, relaxed)), 5)
}
final <- final[order(-final$selected_model_count, -final$validation_support_count,
  -as.integer(final$source_WGCNA_key_module), -abs(final$logFC_discovery),
  final$FDR_discovery, as.integer(final$caution_flag), final$gene), , drop = FALSE]
final$final_signature_rank <- seq_len(nrow(final))
signature_cols <- c("gene", "coefficient_or_weight", "direction", "selected_by_LASSO", "selected_by_RF",
  "selected_by_SVM_RFE", "selected_by_XGBoost", "selected_by_Boruta", "selected_model_count",
  "source_discovery_DEG", "source_WGCNA_key_module", "source_validation_consistent",
  "logFC_discovery", "FDR_discovery", "validation_support_count", "caution_flag",
  "caution_reason", "final_signature_rank")
write_csv(final[, signature_cols], "PPNS_signature_final.csv")
write_csv(sig, "PPNS_signature_integrated_all_candidates.csv")

counts <- aggregate(gene ~ method, selection_long, length)
p <- ggplot2::ggplot(counts, ggplot2::aes(method, gene, fill = method)) +
  ggplot2::geom_col(show.legend = FALSE) +
  ggplot2::labs(title = "PPNS feature selection counts", x = NULL, y = "Selected genes") +
  theme_publication()
save_ggplot(p, file.path(figures_dir, "PPNS_feature_selection_upset.pdf"), 6, 4)

calc_scores <- function(expr, meta, final_sig, dataset_id, training_center = NULL, training_sd = NULL) {
  genes <- intersect(final_sig$gene, rownames(expr))
  coverage <- length(genes) / nrow(final_sig)
  meta <- meta[match(intersect(colnames(expr), meta$sample_id), meta$sample_id), , drop = FALSE]
  expr <- expr[genes, meta$sample_id, drop = FALSE]
  if (length(genes) == 0) {
    return(list(scores = data.frame(), coverage = coverage))
  }
  if (is.null(training_center) || is.null(training_sd) || !all(genes %in% names(training_center))) {
    center <- rowMeans(expr, na.rm = TRUE)
    sdv <- apply(expr, 1, stats::sd, na.rm = TRUE)
  } else {
    center <- training_center[genes]
    sdv <- training_sd[genes]
  }
  sdv[is.na(sdv) | sdv == 0] <- 1
  z <- sweep(sweep(expr, 1, center, "-"), 1, sdv, "/")
  dirs <- ifelse(final_sig$direction[match(genes, final_sig$gene)] == "up", 1, -1)
  zscore <- colMeans(z * dirs, na.rm = TRUE)
  lasso_w <- final_sig$coefficient_or_weight[match(genes, final_sig$gene)]
  lasso_w[is.na(lasso_w)] <- 0
  if (sum(abs(lasso_w)) > 0) {
    lasso_score <- colSums(t(t(z) * lasso_w), na.rm = TRUE) / sum(abs(lasso_w))
  } else {
    lasso_score <- rep(NA_real_, ncol(z))
  }
  ranks <- apply(expr, 2, rank, ties.method = "average")
  ranks <- ranks / nrow(expr)
  ssgsea <- colMeans(ranks * dirs, na.rm = TRUE)
  score <- data.frame(dataset_id = dataset_id, sample_id = colnames(expr),
    PPNS_zscore = zscore, PPNS_LASSO_weighted = lasso_score, PPNS_ssGSEA = ssgsea,
    signature_gene_coverage = coverage, stringsAsFactors = FALSE)
  score <- merge(score, meta, by = "sample_id", all.x = TRUE)
  if ("dataset_id.x" %in% names(score)) {
    score$dataset_id <- score$dataset_id.x
    score$dataset_id.x <- NULL
  }
  if ("dataset_id.y" %in% names(score)) score$dataset_id.y <- NULL
  list(scores = score, coverage = coverage, genes = genes)
}

train_center <- rowMeans(expr_train[final$gene, , drop = FALSE], na.rm = TRUE)
train_sd <- apply(expr_train[final$gene, , drop = FALSE], 1, stats::sd, na.rm = TRUE)
train_scores <- calc_scores(expr_train, meta_train, final, "GSE117261", train_center, train_sd)$scores
write_csv(train_scores, "PPNS_bulk_scores_GSE117261.csv")
training_auc <- save_roc_pdf(train_scores$group, train_scores$PPNS_zscore, "PPNS_bulk_ROC_GSE117261.pdf", "GSE117261 PPNS")
group_test <- stats::wilcox.test(PPNS_zscore ~ group, data = train_scores)
bulk_comp <- data.frame(dataset_id = "GSE117261", comparison = "PAH_vs_Control",
  PAH_mean = mean(train_scores$PPNS_zscore[train_scores$group == "PAH"]),
  Control_mean = mean(train_scores$PPNS_zscore[train_scores$group == "Control"]),
  delta = mean(train_scores$PPNS_zscore[train_scores$group == "PAH"]) -
    mean(train_scores$PPNS_zscore[train_scores$group == "Control"]),
  p_value = group_test$p.value, AUC = training_auc, validation_limited = FALSE)

p <- ggplot2::ggplot(train_scores, ggplot2::aes(group, PPNS_zscore, fill = group)) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  ggplot2::geom_jitter(width = 0.12, size = 1.8, alpha = 0.8) +
  ggplot2::scale_fill_manual(values = group_palette()) +
  ggplot2::labs(title = "GSE117261 PPNS score", x = NULL, y = "PPNS z-score") +
  theme_publication()
save_ggplot(p, file.path(figures_dir, "PPNS_bulk_boxplot_GSE117261.pdf"), 5, 4)

validation_ids <- c("GSE113439", "GSE53408", "GSE15197")
validation_scores <- list()
coverage_rows <- list()
auc_rows <- list()
comp_rows <- list()
for (ds in validation_ids) {
  expr_file <- paste0(ds, "_expression_clean.csv")
  meta_file <- paste0(ds, "_bulk_metadata_clean.csv")
  if (!file.exists(file.path(tables_dir, expr_file)) || !file.exists(file.path(tables_dir, meta_file))) {
    add_warning(paste("Validation clean matrix or metadata missing for", ds))
    next
  }
  expr <- read_expr(expr_file)
  meta <- read_meta(meta_file)
  aligned <- align_expr_meta(expr, meta, c("Control", "PAH"))
  res <- calc_scores(aligned$expr, aligned$meta, final, ds)
  score <- res$scores
  limited <- res$coverage < 0.60
  if (ds == "GSE15197" && limited) add_warning("GSE15197 final signature coverage <60%; marking as partial validation.")
  if (nrow(score) > 0) {
    auc <- auc_value(score$group, score$PPNS_zscore)
    wt <- stats::wilcox.test(PPNS_zscore ~ group, data = score)
    validation_scores[[ds]] <- score
    auc_rows[[ds]] <- data.frame(dataset_id = ds, comparison = "PAH_vs_Control", AUC = auc,
      validation_limited = limited)
    comp_rows[[ds]] <- data.frame(dataset_id = ds, comparison = "PAH_vs_Control",
      PAH_mean = mean(score$PPNS_zscore[score$group == "PAH"]),
      Control_mean = mean(score$PPNS_zscore[score$group == "Control"]),
      delta = mean(score$PPNS_zscore[score$group == "PAH"]) - mean(score$PPNS_zscore[score$group == "Control"]),
      p_value = wt$p.value, AUC = auc, validation_limited = limited)
  } else {
    auc_rows[[ds]] <- data.frame(dataset_id = ds, comparison = "PAH_vs_Control", AUC = NA_real_,
      validation_limited = TRUE)
    comp_rows[[ds]] <- data.frame(dataset_id = ds, comparison = "PAH_vs_Control",
      PAH_mean = NA_real_, Control_mean = NA_real_, delta = NA_real_,
      p_value = NA_real_, AUC = NA_real_, validation_limited = TRUE)
  }
  coverage_rows[[ds]] <- data.frame(dataset_id = ds, n_signature_genes = nrow(final),
    n_mapped_genes = length(res$genes), coverage = res$coverage, validation_limited = limited,
    mapped_genes = paste(res$genes, collapse = ";"))

  if (ds == "GSE15197" && any(meta$group == "PH")) {
    meta_sens <- meta[meta$group %in% c("Control", "PAH", "PH"), , drop = FALSE]
    meta_sens$group[meta_sens$group == "PH"] <- "PAH"
    aligned_sens <- align_expr_meta(expr, meta_sens, c("Control", "PAH"))
    sens <- calc_scores(aligned_sens$expr, aligned_sens$meta, final, "GSE15197_PAH_PH_sensitivity")
    if (nrow(sens$scores) > 0) validation_scores[["GSE15197_PAH_PH_sensitivity"]] <- sens$scores
  }
}
all_val_scores <- if (length(validation_scores) > 0) do.call(rbind, validation_scores) else data.frame()
write_csv(all_val_scores, "PPNS_external_validation_scores.csv")
write_csv(all_val_scores, "PPNS_bulk_scores_all_validation.csv")
auc_df <- if (length(auc_rows) > 0) do.call(rbind, auc_rows) else data.frame()
write_csv(auc_df, "PPNS_external_validation_AUC.csv")
coverage_df <- if (length(coverage_rows) > 0) do.call(rbind, coverage_rows) else data.frame()
write_csv(coverage_df, "PPNS_signature_gene_coverage_by_dataset.csv")
comp_df <- rbind(bulk_comp, if (length(comp_rows) > 0) do.call(rbind, comp_rows) else data.frame())
write_csv(comp_df, "PPNS_group_comparison_summary.csv")

if (nrow(all_val_scores) > 0) {
  p <- ggplot2::ggplot(all_val_scores, ggplot2::aes(group, PPNS_zscore, fill = group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.8) +
    ggplot2::geom_jitter(width = 0.12, size = 1.5, alpha = 0.8) +
    ggplot2::facet_wrap(~dataset_id, scales = "free_x") +
    ggplot2::scale_fill_manual(values = group_palette()) +
    ggplot2::labs(title = "External PPNS validation", x = NULL, y = "PPNS z-score") +
    theme_publication()
  save_ggplot(p, file.path(figures_dir, "PPNS_external_validation_boxplot.pdf"), 8, 5)
  grDevices::pdf(file.path(figures_dir, "PPNS_external_validation_ROC.pdf"), width = 6, height = 6)
  first <- TRUE
  cols <- c("#B83232", "#2B6CB0", "#805AD5")
  i <- 1
  for (ds in unique(all_val_scores$dataset_id)) {
    d <- all_val_scores[all_val_scores$dataset_id == ds & all_val_scores$group %in% c("Control", "PAH"), ]
    if (length(unique(d$group)) < 2) next
    roc <- pROC::roc(factor(d$group, levels = c("Control", "PAH")), d$PPNS_zscore,
      levels = c("Control", "PAH"), direction = "<", quiet = TRUE)
    if (first) {
      plot(roc, col = cols[i], lwd = 2, main = "External validation ROC")
      first <- FALSE
    } else {
      lines(roc, col = cols[i], lwd = 2)
    }
    i <- i + 1
  }
  graphics::abline(0, 1, lty = 2, col = "grey60")
  grDevices::dev.off()
}

performance <- if (length(perf) > 0) do.call(rbind, perf) else data.frame()
write_csv(performance, "PPNS_model_performance_by_method.csv")

cv_auc <- suppressWarnings(mean(performance$CV_AUC, na.rm = TRUE))
if (!is.finite(cv_auc)) cv_auc <- NA_real_
summary <- data.frame(
  n_model_input_genes = nrow(model_input),
  n_LASSO_genes = length(unique(selected$LASSO)),
  n_RF_genes = length(unique(selected$RF)),
  n_SVM_RFE_genes = length(unique(selected$SVM_RFE)),
  n_XGBoost_genes = length(unique(selected$XGBoost)),
  n_Boruta_genes = length(unique(selected$Boruta)),
  n_final_signature_genes = nrow(final),
  final_signature_genes = paste(final$gene, collapse = ";"),
  training_AUC = training_auc,
  cross_validation_AUC = cv_auc,
  GSE113439_AUC = auc_df$AUC[match("GSE113439", auc_df$dataset_id)],
  GSE53408_AUC = auc_df$AUC[match("GSE53408", auc_df$dataset_id)],
  GSE15197_AUC = auc_df$AUC[match("GSE15197", auc_df$dataset_id)],
  signature_gene_coverage_each_validation = paste(paste0(coverage_df$dataset_id, "=", round(coverage_df$coverage, 3)), collapse = ";"),
  PPNS_group_difference_each_dataset = paste(paste0(comp_df$dataset_id, " delta=", round(comp_df$delta, 3)), collapse = ";"),
  warnings = paste(warnings_seen, collapse = " | "),
  next_action = "Proceed to scRNA baseline processing and PPNS single-cell projection only after reviewing overfitting and validation coverage.",
  stringsAsFactors = FALSE
)
write_csv(summary, "PPNS_model_summary.csv")

log_step("Interpretation boundaries:")
log_step("PPNS is a bulk-derived pathological perivascular niche score.")
log_step("Current PPNS is a transcriptomic risk/disease-state score, not a proven mechanism.")
log_step("External validation supports generalization only; it does not establish treatment targets.")
log_step("GSE144932 and GSE236251 were not used for PPNS training.")
log_step("PPNS modeling completed.")
save_session_info(config, "00_run_reviewed_PPNS_modeling")
