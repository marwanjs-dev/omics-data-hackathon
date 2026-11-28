# xgboost on the compound-level representations (consensus, plain-mean level, FPCA scores),
# with and without the limma top-k filter. Same splits (supplied cv_fold), inner tuning and
# class weights as R/run_fda_all.R, so results line up with results/fda/summary_r1.csv.
# Tuned by inner-CV log-loss: k in {50, 100, 300} (limma) and nrounds in {25, 50, 100, 200, 400}.
#
#   Rscript R/fda_xgb.R
# Output: results/fda/P2_{consensus,lvl,fpca}_xgb_*_r1.rds, results/fda/xgb_summary_r1.csv

source("R/fda_common.R"); source("R/fda_representations.R"); source("R/fda_models.R")
ctx <- fda_context(use_gain = TRUE)
R   <- readRDS(file.path(FDA$results_dir, "representations.rds"))

lin  <- rep_linear(abind_first(ctx$arr_train, ctx$arr_test))
mats <- list(consensus = R$mats$consensus, lvl = lin[, grep("^lvl_", colnames(lin))],
             fpca = R$mats$fpca)

compound_approach <- function(X, model, grid) {
  force(X); force(model); force(grid)
  function(train_cmp, test_cmp, ctx, inner) {
    ytr <- ctx$y[match(train_cmp, ctx$cmp)]
    P <- tune_fit(\(a, b, c, p) model(a, b, c, p, ctx$classes), grid,
                  X[train_cmp, , drop = FALSE], ytr, X[test_cmp, , drop = FALSE], inner)
    P <- P[test_cmp, , drop = FALSE]; attributes(P)[c("params")] <- NULL; P
  }
}
cfg <- list()
for (m in names(mats)) for (flt in c("none", "limma"))
  cfg[[sprintf("P2_%s_xgb_%s", m, flt)]] <-
    compound_approach(mats[[m]], m_xgb, tibble(k = if (flt == "none") Inf else c(50, 100, 300)))

oof_new <- imap(cfg, \(fn, nm) {
  t0 <- Sys.time(); o <- run_cv(nm, fn, ctx, n_repeat = 1)
  cat(sprintf("%-26s %5.0f s\n", nm, as.numeric(Sys.time() - t0, units = "secs"))); o
}) |> bind_rows()

# ---- compare with RF / glmnet on the same representations ----------------------------------
ref <- c(outer(c("consensus", "fpca"), c("rf", "glmnet"), \(a, b) sprintf("P2_%s_%s", a, b)))
ref <- c(outer(ref, c("none", "limma"), paste, sep = "_"), "P2_lvl_rf_limma", "P2_lvl_glmnet_limma")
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
  separate_wider_regex(approach, c("P2_", representation = ".*", "_", model = "xgb|rf|glmnet",
                                   "_", filter = "none|limma"), cols_remove = FALSE) |>
  select(representation, filter, model, macro_f1, top1, top3, log_loss) |>
  mutate(representation = factor(representation, c("consensus", "lvl", "fpca")),
         model = factor(model, c("xgb", "rf", "glmnet"))) |>
  arrange(representation, filter, model)
write_csv(tbl, file.path(FDA$results_dir, "xgb_summary_r1.csv"))
print(tbl |> mutate(across(where(is.double), \(x) round(x, 3))), n = Inf)
