# PACE (per-gene FPCA with measurement error, conditional-expectation scores) and functional
# PLS-DA, on the supplied cv_fold with the same splits, inner tuning and class weights as
# R/run_fda_all.R, so results line up with results/fda/summary_r1.csv.
#
#   Rscript R/fda_pace_fpls.R
# Output: results/fda/pace.rds (cached PACE fit), results/fda/P2_pace_*_r1.rds,
#         results/fda/P4_fpls_*_r1.rds, results/fda/pace_fpls_summary_r1.csv

source("R/fda_common.R"); source("R/fda_representations.R"); source("R/fda_models.R")
ctx <- fda_context(use_gain = TRUE)

# ---- PACE fit (unsupervised; cached) ---------------------------------------------------------
pace_file <- file.path(FDA$results_dir, "pace.rds")
if (file.exists(pace_file)) pace <- readRDS(pace_file) else {
  t0 <- Sys.time(); pace <- rep_pace(ctx, K = 3); saveRDS(pace, pace_file)
  cat(sprintf("PACE fitted for %d genes in %.0f s\n", nrow(pace$gene), as.numeric(Sys.time() - t0, units = "secs")))
}
q <- \(x) paste(sprintf("%.2f", quantile(x, c(0.1, 0.5, 0.9))), collapse = " / ")
cat("PACE per gene (10th / median / 90th percentile):\n")
cat("  noise share of total variance (6*sigma2 / total):", q(pace$gene$noise_share), "\n")
cat("  FPC2 / FPC1 eigenvalue:", q(pace$gene$lambda2 / pace$gene$lambda1),
    "  FPC3 / FPC1:", q(pace$gene$lambda3 / pace$gene$lambda1), "\n")
cat("  FPC2 eigenvalue / sigma2 (signal-to-noise of the slope):", q(pace$gene$lambda2 / pace$gene$sigma2), "\n")

# ---- representations -------------------------------------------------------------------------
curves_raw <- unfold_curves(fda_fill(abind_first(ctx$arr_train, ctx$arr_test)))
curves_den <- unfold_curves(pace$denoised)
stopifnot(identical(rownames(curves_raw), rownames(curves_den)))

compound_approach <- function(X, model, grid) {
  force(X); force(model); force(grid)
  function(train_cmp, test_cmp, ctx, inner) {
    ytr <- ctx$y[match(train_cmp, ctx$cmp)]
    P <- tune_fit(\(a, b, c, p) model(a, b, c, p, ctx$classes), grid,
                  X[train_cmp, , drop = FALSE], ytr, X[test_cmp, , drop = FALSE], inner)
    P <- P[test_cmp, , drop = FALSE]; attributes(P)[c("params")] <- NULL; P
  }
}
kf <- c(50, 100, 300); nc <- c(2, 5, 10)
cfg <- list()
for (flt in c("none", "limma")) {
  k <- if (flt == "none") Inf else kf
  cfg[[sprintf("P2_pace_rf_%s", flt)]]     <- compound_approach(pace$scores, m_rf, tibble(k = k))
  cfg[[sprintf("P2_pace_glmnet_%s", flt)]] <- compound_approach(pace$scores, m_glmnet, tibble(k = k))
  cfg[[sprintf("P2_pace_knn_%s", flt)]]    <- compound_approach(pace$scores, m_knn, expand_grid(k = k, nn = c(1, 3, 5, 7)))
  cfg[[sprintf("P2_pace_plsda_%s", flt)]]  <- compound_approach(pace$scores, m_plsda, expand_grid(k = k, ncomp = nc))
  cfg[[sprintf("P4_fpls_raw_%s", flt)]]      <- compound_approach(curves_raw, m_fpls, expand_grid(k = k, ncomp = nc))
  cfg[[sprintf("P4_fpls_denoised_%s", flt)]] <- compound_approach(curves_den, m_fpls, expand_grid(k = k, ncomp = nc))
}
oof_new <- imap(cfg, \(fn, nm) {
  t0 <- Sys.time(); o <- run_cv(nm, fn, ctx, n_repeat = 1)
  cat(sprintf("%-26s %5.0f s\n", nm, as.numeric(Sys.time() - t0, units = "secs"))); o
}) |> bind_rows()

# ---- compare with consensus / FPCA / level -------------------------------------------------
ref <- c(outer(c("consensus", "fpca"), c("rf", "glmnet", "knn", "plsda"), \(a, b) sprintf("P2_%s_%s", a, b)))
ref <- c(outer(ref, c("none", "limma"), paste, sep = "_"), "P2_lvl_glmnet_limma", "P2_lvl_rf_limma")
oof_ref <- map(ref, \(n) {
  f <- file.path(FDA$results_dir, sprintf("%s_r1.rds", n))
  if (file.exists(f)) readRDS(f) |> mutate(approach = n)
}) |> bind_rows()
oof <- bind_rows(oof_new, oof_ref)

top3 <- oof |> nest(.by = approach) |>
  mutate(top3 = map_dbl(data, \(d) {
    S <- as.matrix(d[, ctx$classes]); y <- as.character(ctx$y[match(d$compound, ctx$cmp)])
    mean(map_lgl(seq_along(y), \(i) y[i] %in% colnames(S)[order(-S[i, ])[1:3]]))
  })) |> select(approach, top3)

tbl <- score_cv(oof, ctx) |> left_join(top3, by = "approach") |>
  mutate(filter = str_extract(approach, "(none|limma)$"),
         representation = str_remove(approach, "^P[0-9]_") |> str_remove("_(none|limma)$")) |>
  select(representation, filter, macro_f1, top1, top3, log_loss) |>
  arrange(desc(macro_f1))
write_csv(tbl, file.path(FDA$results_dir, "pace_fpls_summary_r1.csv"))
print(tbl |> mutate(across(where(is.double), \(x) round(x, 3))), n = Inf)
