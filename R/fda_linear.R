# Linear-only functional representation: each gene's dose curve is reduced to a straight line in
# log10(dose), z(d) ~ level + slope * (log10 d - centre). Curvature and higher shape are dropped.
# Compared on the supplied cv_fold with the same models, inner tuning and limma filter as
# R/run_fda_all.R (Phase 2), so the results line up with results/fda/summary_r1.csv.
#
#   Rscript R/fda_linear.R
# Output: results/fda/P2_{lin,cns_slope}_*_r1.rds, results/fda/linear_summary_r1.csv

source("R/fda_common.R"); source("R/fda_representations.R"); source("R/fda_models.R")
ctx <- fda_context(use_gain = TRUE)
R   <- readRDS(file.path(FDA$results_dir, "representations.rds"))

# rep_linear() (level + slope per gene) lives in R/fda_representations.R
arr <- abind_first(ctx$arr_train, ctx$arr_test)
lin <- rep_linear(arr)
cns <- R$mats$consensus[rownames(lin), ]
mats <- list(lin = lin, cns_slope = cbind(cns, lin[, grep("^slp_", colnames(lin))]))

# How much of each gene curve does the straight line explain? (training compounds, active genes)
A  <- arr[ctx$cmp, , ]; ok <- complete.cases(A[, , 1])
fit_r2 <- sapply(which(ok), \(i) {
  Y <- A[i, , ]; x <- FDA$ld - mean(FDA$ld)
  b <- colSums(x * Y) / sum(x^2); res <- sweep(Y, 2, colMeans(Y)) - outer(x, b)
  act <- apply(abs(Y), 2, max) > 2                           # genes that respond somewhere
  1 - sum(res[, act]^2) / sum(sweep(Y, 2, colMeans(Y))[, act]^2)
})
cat(sprintf("straight line explains %.0f%% (median over compounds) of within-gene dose variation of responding genes\n",
            100 * median(fit_r2)))

# ---- approaches (same constructor as run_fda_all.R) ----------------------------------------
compound_approach <- function(X, model, grid) {
  force(X); force(model); force(grid)
  function(train_cmp, test_cmp, ctx, inner) {
    ytr <- ctx$y[match(train_cmp, ctx$cmp)]
    P <- tune_fit(\(a, b, c, p) model(a, b, c, p, ctx$classes), grid,
                  X[train_cmp, , drop = FALSE], ytr, X[test_cmp, , drop = FALSE], inner)
    P <- P[test_cmp, , drop = FALSE]; attributes(P)[c("params")] <- NULL; P
  }
}
kf <- c(50, 100, 300)
cfg <- list()
for (m in names(mats)) for (flt in c("none", "limma")) {
  k <- if (flt == "none") Inf else kf
  cfg[[sprintf("P2_%s_rf_%s", m, flt)]]     <- compound_approach(mats[[m]], m_rf, tibble(k = k))
  cfg[[sprintf("P2_%s_glmnet_%s", m, flt)]] <- compound_approach(mats[[m]], m_glmnet, tibble(k = k))
  cfg[[sprintf("P2_%s_knn_%s", m, flt)]]    <- compound_approach(mats[[m]], m_knn, expand_grid(k = k, nn = c(1, 3, 5, 7)))
}
oof_new <- imap(cfg, \(fn, nm) { cat("running", nm, "\n"); run_cv(nm, fn, ctx, n_repeat = 1) }) |> bind_rows()

# ---- compare with the existing consensus / FPCA results ------------------------------------
ref_names <- c(outer(c("consensus", "fpca"), c("rf", "glmnet", "knn"), \(a, b) paste0("P2_", a, "_", b)))
ref_names <- c(outer(ref_names, c("none", "limma"), paste, sep = "_"))
oof_ref <- map(ref_names, \(n) readRDS(file.path(FDA$results_dir, sprintf("%s_r1.rds", n))) |>
                 mutate(approach = n)) |> bind_rows()
oof <- bind_rows(oof_new, oof_ref)

top3 <- oof |> nest(.by = approach) |>
  mutate(top3 = map_dbl(data, \(d) {
    S <- as.matrix(d[, ctx$classes]); y <- as.character(ctx$y[match(d$compound, ctx$cmp)])
    mean(map_lgl(seq_along(y), \(i) y[i] %in% colnames(S)[order(-S[i, ])[1:3]]))
  })) |> select(approach, top3)

tbl <- score_cv(oof, ctx) |> left_join(top3, by = "approach") |>
  separate_wider_regex(approach, c("P2_", representation = ".*", "_", model = "rf|glmnet|knn", "_", filter = "none|limma"),
                       cols_remove = FALSE) |>
  select(representation, model, filter, macro_f1, top1, top3, log_loss) |>
  mutate(representation = factor(representation, c("consensus", "lin", "cns_slope", "fpca"))) |>
  arrange(model, filter, representation)
write_csv(tbl, file.path(FDA$results_dir, "linear_summary_r1.csv"))
print(tbl |> mutate(across(where(is.double), \(x) round(x, 3))), n = Inf)

# Which features does limma rank highest on all 86 training compounds? (levels vs slopes)
r <- limma_rank(mats$cns_slope[ctx$cmp, ], ctx$y)
for (k in c(50, 100, 300))
  cat(sprintf("top %d limma features in cns_slope: %d levels, %d slopes, %d potency\n", k,
              sum(grepl("^cns_", colnames(mats$cns_slope)[r[1:k]])),
              sum(grepl("^slp_", colnames(mats$cns_slope)[r[1:k]])),
              sum(grepl("^pot_", colnames(mats$cns_slope)[r[1:k]]))))
