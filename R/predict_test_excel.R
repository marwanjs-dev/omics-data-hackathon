# Fit the model_batch.qmd models (glmnet, random forest, xgboost) on the whole of X_train,
# with balanced weights and without weights, and predict class probabilities for X_test.
# No batch correction (as in model_batch_cvfold_nocorr*.html). MG-132 is removed, as in training.
#
# Run from the project root:  Rscript R/predict_test_excel.R
# Output: results/test_predictions.xlsx

suppressMessages(library(openxlsx))

# ---- reuse the code from model_batch.qmd so the models are exactly the same -----------------
chunk <- function(file, label) {
  txt <- readLines(file)
  s <- grep(sprintf("^#\\| label: %s$", label), txt)
  e <- which(txt == "```" & seq_along(txt) > s)[1]
  txt[(s + 1):(e - 1)]
}
run_chunks <- function(file, labels, envir) {
  for (l in labels) eval(parse(text = chunk(file, l)), envir = envir)
}

out_file <- "results/test_predictions.xlsx"
fits <- list()
for (wt in c("balanced", "none")) {
  env <- new.env()
  env$params <- list(n_repeat = 1, correction = FALSE, weights = wt)
  suppressMessages(run_chunks("model_batch.qmd", c("setup", "models", "metrics"), env))
  fits[[wt]] <- env
}
e <- fits[[1]]                                   # data, classes, helpers are the same in both
train <- e$train; test <- e$test; classes <- e$classes; probes <- e$probes

X_train <- as.matrix(train[, probes])
X_test  <- as.matrix(test[, probes])
y_train <- factor(train$moa, levels = classes)
inner_map <- e$group_folds(train, 3, seed = 7)    # inner tuning folds, as in the `final` chunk
inner     <- inner_map$fold[match(train$compound, inner_map$compound)] + 1

grid <- expand.grid(model = e$models, weights = c("balanced", "none"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), \(i) {
  g <- grid[i, ]; f <- fits[[g$weights]]
  set.seed(1)
  P <- f$fit_predict(g$model, X_train, y_train, f$balanced_weights(train), inner, X_test)
  S <- f$to_compound(P, test$compound, f$activity(X_test))
  list(P = P, S = S[sort(unique(test$compound)), classes])
}, mc.cores = min(6, parallel::detectCores() - 1), mc.preschedule = FALSE)
names(res) <- sprintf("%s_%s", grid$model, ifelse(grid$weights == "balanced", "weighted", "unweighted"))

# ---- assemble tables -------------------------------------------------------------------------
top_k <- function(S, k) apply(S, 1, \(p) names(sort(p, decreasing = TRUE))[k])
compound_sheet <- function(S) {
  data.frame(compound = rownames(S), predicted_class = top_k(S, 1),
             max_probability = apply(S, 1, max), second_class = top_k(S, 2),
             third_class = top_k(S, 3), S, check.names = FALSE, row.names = NULL)
}
signature_sheet <- function(P) {
  data.frame(sample_id = test$sample_id, compound = test$compound, dose_um = test$dose_um,
             active_probes = e$activity(X_test), predicted_class = classes[max.col(P, "first")],
             P, check.names = FALSE, row.names = NULL)
}
calls <- data.frame(compound = rownames(res[[1]]$S),
                    sapply(res, \(r) top_k(r$S, 1)), check.names = FALSE)
calls$n_configs_agreeing_with_rf_weighted <- rowSums(calls[, names(res)] == calls$rf_weighted)

readme <- data.frame(item = c(
  "What", "Training data", "Batch correction", "Models", "Weights",
  "compound_* sheets", "signature_* sheets", "top_calls", "CV reference (cv_fold, compound level)"),
  description = c(
  "Class probabilities for X_test from the model_batch.qmd models, refitted on the whole of X_train.",
  sprintf("%d signatures from %d compounds; MG-132 (BRD-K60230970) removed.", nrow(train), length(unique(train$compound))),
  "None (raw level-5 z-scores).",
  "glmnet: multinomial elastic net, alpha 0.5, lambda by inner grouped 3-fold CV. rf: ranger, 1000 trees. xgboost: eta 0.05, depth 4, rounds by inner CV with early stopping.",
  "weighted = balanced weights (each compound and each class gets equal total weight); unweighted = every signature weight 1.",
  "One row per test compound (29). Probabilities are the activity-weighted mean over its 6 doses, as used for submissions. Rows sum to 1. The highest probability in each row is highlighted.",
  "One row per test signature (174 = 29 compounds x 6 doses). Rows sum to 1. The highest probability in each row is highlighted.",
  "Predicted class per compound for all 6 model x weights combinations.",
  "macro-F1 / top-1 / top-3: rf weighted 0.755 / 0.791 / 0.814; rf unweighted 0.644 / 0.721 / 0.826; glmnet weighted 0.643 / 0.674 / 0.837; glmnet unweighted 0.597 / 0.686 / 0.826; xgboost weighted 0.666 / 0.733 / 0.849; xgboost unweighted 0.656 / 0.733 / 0.849."))

# ---- write workbook --------------------------------------------------------------------------
wb <- createWorkbook()
hdr <- createStyle(textDecoration = "bold", fgFill = "#EEF3FB", border = "bottom")
num <- createStyle(numFmt = "0.000")
add <- function(name, df, prob_cols = NULL, widths = "auto") {
  addWorksheet(wb, name)
  writeData(wb, name, df, headerStyle = hdr)
  freezePane(wb, name, firstRow = TRUE, firstCol = TRUE)
  if (length(prob_cols)) addStyle(wb, name, num, rows = 2:(nrow(df) + 1), cols = prob_cols,
                                  gridExpand = TRUE)
  setColWidths(wb, name, cols = seq_along(df), widths = widths)
}
# Highlight the highest class probability in each row
top <- createStyle(fgFill = "#FFD966", textDecoration = "bold")
highlight_max <- function(name, df) {
  cls <- which(names(df) %in% classes)
  best <- cls[max.col(as.matrix(df[, cls]), ties.method = "first")]
  for (r in seq_len(nrow(df)))
    addStyle(wb, name, top, rows = r + 1, cols = best[r], stack = TRUE)
}
add("README", readme, widths = c(30, 140))
add("top_calls", calls)
for (n in names(res)) {
  cs <- compound_sheet(res[[n]]$S)
  add(paste0("compound_", n), cs, prob_cols = which(names(cs) %in% c("max_probability", classes)))
  highlight_max(paste0("compound_", n), cs)
}
for (n in names(res)) {
  ss <- signature_sheet(res[[n]]$P)
  add(paste0("signature_", n), ss, prob_cols = which(names(ss) %in% classes))
  highlight_max(paste0("signature_", n), ss)
}
saveWorkbook(wb, out_file, overwrite = TRUE)

cat("Wrote", out_file, "with sheets:\n ", paste(names(wb), collapse = "\n  "), "\n\n")
print(calls, row.names = FALSE)
stopifnot(all(abs(sapply(res, \(r) range(rowSums(r$S)))) - 1 < 1e-6))
