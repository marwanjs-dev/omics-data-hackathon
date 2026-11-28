# Phase 0 baseline: consensus signature + potency features, random forest (all features).
# Re-implements `consensus / all / rf` from model_dose.qmd on the shared infrastructure;
# its CV score must match (0.677 macro-F1, 5 repeats) before other approaches are trusted.

consensus_features <- function(arr) {
  act <- fda_activity(arr)                                   # compounds x 6, NA = missing dose
  cns <- t(sapply(seq_len(dim(arr)[1]), \(i) {
    o <- !is.na(act[i, ]); w <- act[i, o] |> expm1() |> (\(a) a + 1)()
    colSums(arr[i, o, , drop = FALSE][1, , ] * w) / sum(w)
  }))
  colnames(cns) <- paste0("cns_", dimnames(arr)[[3]])
  pot <- t(apply(act, 1, \(a) approx(seq_along(a), a, xout = seq_along(a), rule = 2)$y))
  colnames(pot) <- paste0("pot_d", 1:6)
  out <- cbind(cns, pot); rownames(out) <- dimnames(arr)[[1]]
  out
}

a00_baseline <- function(train_cmp, test_cmp, ctx, inner) {
  F  <- ctx$cache$consensus %||% consensus_features(ctx$arr_train)
  ytr <- droplevels(ctx$y[match(train_cmp, ctx$cmp)])
  fit <- ranger::ranger(x = F[train_cmp, ], y = ytr, probability = TRUE, num.trees = 1000,
                        min.node.size = 2, case.weights = fda_class_weights(ytr),
                        num.threads = 1, seed = 1)
  P <- predict(fit, F[test_cmp, , drop = FALSE], num.threads = 1)$predictions[, levels(ytr), drop = FALSE]
  rownames(P) <- test_cmp
  fda_pad(P, levels(ytr), ctx$classes)
}
