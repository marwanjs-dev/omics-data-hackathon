# Shared infrastructure for the functional-data-analysis (FDA) approaches.
# See ANALYSIS_PLAN_FDA.md. Source from the project root:  source("R/fda_common.R")
#
# Every approach is a function
#     fit_predict(train_cmp, test_cmp, ctx, inner) -> matrix [test_cmp x classes] of probabilities
# where `train_cmp` / `test_cmp` are compound ids, `ctx` is the shared context built by
# fda_context(), and `inner` is an integer inner-fold id per train compound (for tuning).
# run_cv() evaluates it on exactly the same splits as model_batch.qmd / model_dose.qmd.

suppressMessages({
  library(tidyverse)
  library(parallel)
})

FDA <- list(
  doses       = c(0.04, 0.12, 0.37, 1.11, 3.33, 10),
  qc_compound = "BRD-K60230970",   # MG-132, positive control in X_train
  bz_compound = "BRD-K50691590",   # bortezomib, positive control in X_unlabeled
  results_dir = "results/fda",
  n_cores     = max(1, parallel::detectCores() - 1)
)
FDA$ld <- log10(FDA$doses)

# ---- data ---------------------------------------------------------------------------------
fda_load <- function(data_dir = "data") {
  rd <- function(f) read_csv(file.path(data_dir, f), show_col_types = FALSE)
  x_train <- rd("X_train.csv.gz")
  probes  <- grep("_at$", names(x_train), value = TRUE)
  exp_of  <- function(id) str_extract(id, "^REP\\.A\\d+")
  # Same construction (and row order) as model_batch.qmd, so the CV splits are identical.
  train_all <- rd("meta_train.csv") |>
    inner_join(rd("y_train.csv"), by = "sample_id") |>
    inner_join(x_train |> select(sample_id, all_of(probes)), by = "sample_id") |>
    mutate(experiment = exp_of(sample_id), .after = sample_id)
  test <- rd("meta_test.csv") |>
    inner_join(rd("X_test.csv.gz") |> select(sample_id, all_of(probes)), by = "sample_id") |>
    mutate(experiment = exp_of(sample_id), .after = sample_id)
  unl <- rd("X_unlabeled.csv.gz") |>
    filter(compound != FDA$bz_compound) |>
    mutate(experiment = exp_of(sample_id), .after = sample_id)
  list(classes = readLines(file.path(data_dir, "classes.txt")), probes = probes,
       qc = filter(train_all, compound == FDA$qc_compound),
       train = filter(train_all, compound != FDA$qc_compound),
       test = test, unl = unl)
}

# ---- batch correction (gain from MG-132; see batch_effect.qmd / model_batch.qmd) -----------
fda_gain_table <- function(qc, probes) {
  M <- as.matrix(qc[, probes]); cons <- apply(M, 2, median)
  tibble(experiment = qc$experiment, gain = apply(M, 1, \(r) coef(lm(r ~ cons))[2])) |>
    summarise(gain = median(gain), .by = experiment)
}
fda_correct <- function(df, probes, gain_tbl = NULL) {
  X <- as.matrix(df[, probes])
  if (is.null(gain_tbl)) return(X)
  X / gain_tbl$gain[match(df$experiment, gain_tbl$experiment)]
}

# ---- functional representation: compounds x doses x probes array ---------------------------
# NA where a dose is missing (one training compound lacks 10 uM; among unlabeled compounds, 20 have
# 5 doses and 6 have 4). Repeated signatures at the same dose (10 unlabeled compounds) are averaged.
fda_array <- function(df, X) {
  cmp <- sort(unique(df$compound))
  di  <- match(round(df$dose_um, 2), FDA$doses); stopifnot(!anyNA(di))
  key <- paste(match(df$compound, cmp), di)
  Xa  <- rowsum(X, key, reorder = FALSE); Xa <- Xa / as.vector(table(key)[rownames(Xa)])
  rc  <- as.integer(sub(" .*", "", rownames(Xa))); dd <- as.integer(sub(".* ", "", rownames(Xa)))
  arr <- array(NA_real_, c(length(cmp), length(FDA$doses), ncol(X)),
               dimnames = list(cmp, as.character(FDA$doses), colnames(X)))
  for (j in seq_len(ncol(X))) arr[cbind(rc, dd, j)] <- Xa[, j]
  arr
}

# Fill missing doses per curve by linear interpolation on log-dose (constant at the ends).
fda_fill <- function(arr) {
  miss <- which(apply(is.na(arr[, , 1, drop = FALSE]), 1, any))
  for (i in miss) {
    o <- !is.na(arr[i, , 1])
    for (j in seq_len(dim(arr)[3]))
      arr[i, , j] <- approx(FDA$ld[o], arr[i, o, j], xout = FDA$ld, rule = 2)$y
  }
  arr
}

# Activity (log1p of probes with |z| > 2) per compound x dose
fda_activity <- function(arr) apply(arr, c(1, 2), \(v) if (all(is.na(v))) NA else log1p(sum(abs(v) > 2)))

# ---- context shared by all approaches ------------------------------------------------------
fda_context <- function(use_gain = TRUE, data_dir = "data") {
  d  <- fda_load(data_dir)
  gt <- if (use_gain) fda_gain_table(d$qc, d$probes) else NULL
  mk <- \(df) fda_array(df, fda_correct(df, d$probes, gt))
  arr_train <- mk(d$train); arr_test <- mk(d$test); arr_unl <- mk(d$unl)
  truth <- d$train |> distinct(compound, moa) |> deframe()
  list(classes = d$classes, probes = d$probes, gain = gt, use_gain = use_gain,
       train = d$train, test = d$test,           # signature-level tables (for hybrid approaches)
       arr_train = arr_train, arr_test = arr_test, arr_unl = arr_unl,
       cmp = dimnames(arr_train)[[1]],
       y = factor(truth[dimnames(arr_train)[[1]]], levels = d$classes))
}

# ---- splits (identical to model_batch.qmd and model_dose.qmd) -------------------------------
fda_group_folds <- function(df, k, seed) {
  set.seed(seed)
  df |>
    distinct(compound, moa) |>
    slice_sample(prop = 1) |>
    mutate(fold = (row_number() + sample.int(k, 1)) %% k, .by = moa) |>
    select(compound, fold)
}
fda_splits <- function(train, n_repeat = 5) {
  c(list(train |> distinct(compound, fold = cv_fold)),
    map(seq_len(n_repeat - 1), \(r) fda_group_folds(train, 4, seed = 100 + r)))
}

# ---- helpers for approaches ----------------------------------------------------------------
fda_class_weights <- function(y) { w <- 1 / table(y)[as.character(y)]; as.numeric(w / mean(w)) }
fda_pad <- function(P, lv, classes) {
  out <- matrix(0, nrow(P), length(classes), dimnames = list(rownames(P), classes))
  out[, lv] <- P
  out
}
# One-way ANOVA F per column (compound level). Use inside the training fold only.
fda_anova_f <- function(X, y) {
  y <- droplevels(y); K <- nlevels(y); n <- nrow(X); nk <- as.vector(table(y))
  muk <- rowsum(X, y) / nk
  ssb <- colSums(nk * sweep(muk, 2, colMeans(X))^2)
  ssw <- colSums((X - muk[as.integer(y), , drop = FALSE])^2)
  (ssb / (K - 1)) / (ssw / (n - K) + 1e-12)
}

# ---- metrics (compound level) --------------------------------------------------------------
fda_metrics <- function(S, y, classes) {
  y <- as.character(y)
  P <- S / rowSums(S)
  pred <- classes[max.col(S, ties.method = "first")]
  labs <- sort(unique(y))
  per <- map_dfr(labs, \(c) {
    tp <- sum(pred == c & y == c); rec <- tp / sum(y == c)
    prec <- if (sum(pred == c)) tp / sum(pred == c) else 0
    tibble(class = c, recall = rec, f1 = if (rec + prec > 0) 2 * rec * prec / (rec + prec) else 0)
  })
  tibble(macro_f1 = mean(per$f1), balanced_accuracy = mean(per$recall), top1 = mean(pred == y),
         log_loss = -mean(log(pmax(P[cbind(seq_along(y), match(y, classes))], 1e-6))))
}

# ---- cross-validation runner ---------------------------------------------------------------
# Returns (and caches) out-of-fold compound probabilities for every repeat x fold.
run_cv <- function(name, fit_predict, ctx, n_repeat = 5, rerun = FALSE, cores = FDA$n_cores) {
  dir.create(FDA$results_dir, showWarnings = FALSE, recursive = TRUE)
  cache <- file.path(FDA$results_dir, sprintf("%s_r%d.rds", name, n_repeat))
  if (!rerun && file.exists(cache)) return(readRDS(cache))
  splits <- fda_splits(ctx$train, n_repeat)
  tasks  <- expand_grid(rep = seq_len(n_repeat), fold = 0:3)
  one <- function(i) {
    t   <- tasks[i, ]
    fid <- splits[[t$rep]]$fold[match(ctx$cmp, splits[[t$rep]]$compound)]
    tr  <- ctx$cmp[fid != t$fold]; te <- ctx$cmp[fid == t$fold]
    im  <- fda_group_folds(tibble(compound = tr, moa = as.character(ctx$y[match(tr, ctx$cmp)])),
                           3, seed = 1000 * t$rep + t$fold)
    inner <- im$fold[match(tr, im$compound)]
    P <- fit_predict(tr, te, ctx, inner)
    stopifnot(identical(rownames(P), te), identical(colnames(P), ctx$classes))
    as_tibble(P) |> mutate(compound = te, rep = t$rep, fold = t$fold, .before = 1)
  }
  t0  <- Sys.time()
  oof <- bind_rows(mclapply(seq_len(nrow(tasks)), one, mc.cores = cores, mc.preschedule = FALSE))
  attr(oof, "seconds") <- as.numeric(Sys.time() - t0, units = "secs")
  oof$approach <- name
  saveRDS(oof, cache)
  oof
}

score_cv <- function(oof, ctx) {
  oof |>
    nest(.by = c(approach, rep)) |>
    mutate(m = map(data, \(d) fda_metrics(as.matrix(d[, ctx$classes]),
                                          ctx$y[match(d$compound, ctx$cmp)], ctx$classes))) |>
    select(-data) |> unnest(m)
}

# Paired comparison of approaches against a reference approach (same splits)
compare_cv <- function(scores, reference) {
  ref <- scores |> filter(approach == reference) |> select(rep, ref = macro_f1)
  scores |>
    left_join(ref, by = "rep") |>
    summarise(sd = sd(macro_f1), delta_vs_ref = mean(macro_f1 - ref),
              repeats_better = sum(macro_f1 > ref), log_loss = mean(log_loss),
              macro_f1 = mean(macro_f1), .by = approach) |>
    relocate(macro_f1, .after = approach) |>
    arrange(desc(macro_f1))
}

# Reference results from model_batch.qmd (signature-level) as compound-level oof, same format.
reference_signature_oof <- function(ctx, method = "gain", model = "rf",
                                    path = "results/model_batch_cv.rds") {
  readRDS(path) |>
    filter(method == !!method, model == !!model) |>
    nest(.by = rep) |>
    mutate(S = map(data, \(d) {
      P <- as.matrix(d[, ctx$classes]) * (d$w + 1)
      S <- rowsum(P, d$compound) / as.vector(rowsum(d$w + 1, d$compound))
      as_tibble(S, rownames = "compound")
    })) |>
    select(rep, S) |> unnest(S) |>
    mutate(approach = sprintf("ref_signature_%s_%s", model, method))
}
