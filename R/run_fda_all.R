# Run the whole FDA plan (ANALYSIS_PLAN_FDA.md, Phases 1-5).
#   Rscript R/run_fda_all.R            # supplied cv_fold only (meta_train.csv), 4 folds
#   Rscript R/run_fda_all.R 5          # cv_fold + 4 extra stratified grouped splits
# Results: results/fda/*.rds, results/fda/summary_r<n>.csv, results/submission_fda_*.csv

source("R/fda_common.R"); source("R/fda_representations.R"); source("R/fda_models.R")
args     <- commandArgs(trailingOnly = TRUE)
n_repeat <- if (length(args)) as.integer(args[1]) else 1L
dir.create(FDA$results_dir, showWarnings = FALSE, recursive = TRUE)
logf <- file.path(FDA$results_dir, sprintf("log_r%d.txt", n_repeat))
say  <- function(...) { msg <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...))
                        cat(msg, "\n"); cat(msg, "\n", file = logf, append = TRUE) }
say("start: n_repeat = %d (%s)", n_repeat, if (n_repeat == 1) "supplied cv_fold only" else "repeated")

# ---- Phase 1: representations (cached; unsupervised, unlabeled + training X) --------------
ctx <- fda_context(use_gain = TRUE)
rep_file <- file.path(FDA$results_dir, "representations.rds")
if (file.exists(rep_file)) {
  R <- readRDS(rep_file)
} else {
  a  <- .all_arr(ctx)
  fp <- fit_fpca_pooled(curves_of(a$fit))
  mf <- fit_mfpca(a$fit)
  fpca <- rep_fpca_pooled(ctx, fp)
  reg  <- rep_registered(ctx, fp)
  hill <- rep_hill(ctx)
  E    <- eigengene_curves(ctx, mf)
  R <- list(
    mats = list(consensus = rep_consensus(ctx), fpca = fpca, mfpca = rep_mfpca(ctx, mf),
                registered = reg, fpca_hill = cbind(fpca, hill), hill = hill,
                eig10 = do.call(cbind, E[1:10]), activity = fda_activity(a$use)),
    fpca_fit = fp[c("lambda", "gcv", "varprop", "harm_coef", "mean_coef", "basis")],
    mfpca_fit = list(varprop = mf$varprop, gene_varprop = mf$gene_varprop),
    shifts = attr(reg, "shifts"))
  for (m in names(R$mats)) attributes(R$mats[[m]])[c("fit", "shifts")] <- NULL
  saveRDS(R, rep_file)
}
say("representations: %s", paste(sprintf("%s %dx%d", names(R$mats), map_int(R$mats, nrow), map_int(R$mats, ncol)),
                                 collapse = "; "))

# Signature-level table for H0/H1 (train + test signatures, gain-corrected)
sig_all <- bind_rows(ctx$train |> select(sample_id, compound, dose_um, experiment, all_of(ctx$probes)),
                     ctx$test  |> select(sample_id, compound, dose_um, experiment, all_of(ctx$probes)))
sig_X   <- fda_correct(sig_all, ctx$probes, ctx$gain)
sig_act <- rowSums(abs(sig_X) > 2)

# ---- approach constructors -----------------------------------------------------------------
compound_approach <- function(mat, model, grid) {
  force(mat); force(model); force(grid)
  function(train_cmp, test_cmp, ctx, inner) {
    ytr <- ctx$y[match(train_cmp, ctx$cmp)]
    X <- R$mats[[mat]]
    P <- tune_fit(\(a, b, c, p) model(a, b, c, p, ctx$classes), grid,
                  X[train_cmp, , drop = FALSE], ytr, X[test_cmp, , drop = FALSE], inner)
    P <- P[test_cmp, , drop = FALSE]; attributes(P)[c("params")] <- NULL; P
  }
}
signature_approach <- function(extra = NULL) {     # signature-level RF (+ appended compound features)
  force(extra)
  function(train_cmp, test_cmp, ctx, inner) {
    tr <- sig_all$compound %in% train_cmp; te <- sig_all$compound %in% test_cmp
    X <- sig_X
    if (!is.null(extra)) X <- cbind(X, do.call(cbind, map(extra, \(m) R$mats[[m]][sig_all$compound, , drop = FALSE])))
    ytr <- droplevels(ctx$y[match(sig_all$compound[tr], ctx$cmp)])
    w <- tibble(c = sig_all$compound[tr], y = ytr) |> mutate(nc = n(), .by = c) |>
      mutate(nk = n_distinct(c), .by = y) |> transmute(w = 1 / (nc * nk)) |> pull(w)
    fit <- ranger::ranger(x = X[tr, ], y = ytr, probability = TRUE, num.trees = 1000,
                          case.weights = w / mean(w), num.threads = 1, seed = 1)
    P <- predict(fit, X[te, , drop = FALSE], num.threads = 1)$predictions[, levels(ytr), drop = FALSE]
    wt <- sig_act[te] + 1
    S <- rowsum(P * wt, sig_all$compound[te]) / as.vector(rowsum(wt, sig_all$compound[te]))
    fda_pad(S[test_cmp, , drop = FALSE], levels(ytr), ctx$classes)
  }
}

kf <- c(50, 100, 300)   # limma top-k grid
cfg <- list()
add <- function(name, phase, fn) cfg[[name]] <<- list(name = name, phase = phase, fn = fn)

# Phase 2: classifiers x representations x (no filter | limma top-k)
for (m in c("consensus", "fpca", "registered", "fpca_hill")) {
  for (flt in c("none", "limma")) {
    k <- if (flt == "none") Inf else kf
    add(sprintf("P2_%s_glmnet_%s", m, flt), 2, compound_approach(m, m_glmnet, tibble(k = k)))
    add(sprintf("P2_%s_rf_%s", m, flt),     2, compound_approach(m, m_rf, tibble(k = k)))
    add(sprintf("P2_%s_svm_%s", m, flt),    2, compound_approach(m, m_svm, expand_grid(k = k, cost = c(0.01, 0.1, 1))))
    add(sprintf("P2_%s_knn_%s", m, flt),    2, compound_approach(m, m_knn, expand_grid(k = k, nn = c(1, 3, 5, 7))))
    add(sprintf("P2_%s_plsda_%s", m, flt),  2, compound_approach(m, m_plsda, expand_grid(k = k, ncomp = c(2, 5, 10))))
  }
  add(sprintf("P3_%s_pam", m), 3, compound_approach(m, m_pam, NULL))
}
add("P2_mfpca_glmnet", 2, compound_approach("mfpca", m_glmnet, tibble(k = Inf)))
add("P2_mfpca_rf",     2, compound_approach("mfpca", m_rf, tibble(k = Inf)))
add("P2_mfpca_svm",    2, compound_approach("mfpca", m_svm, expand_grid(k = Inf, cost = c(0.01, 0.1, 1))))
add("P2_mfpca_knn",    2, compound_approach("mfpca", m_knn, expand_grid(k = Inf, nn = c(1, 3, 5, 7))))
add("P2_mfpca_plsda",  2, compound_approach("mfpca", m_plsda, expand_grid(k = Inf, ncomp = c(2, 5, 10))))
add("P3_mfpca_pam",    3, compound_approach("mfpca", m_pam, NULL))

# Phase 3: embedded selection
add("P3_fpca_grpnet",       3, compound_approach("fpca", m_grpnet, NULL))
add("P3_registered_grpnet", 3, compound_approach("registered", m_grpnet, NULL))
add("P3_fpca_sparsegl",     3, compound_approach("fpca", m_sparsegl, NULL))
add("P3_consensus_splsda",  3, compound_approach("consensus", m_splsda, expand_grid(ncomp = c(2, 5), keepX = c(10, 50, 200))))
add("P3_fpca_splsda",       3, compound_approach("fpca", m_splsda, expand_grid(ncomp = c(2, 5), keepX = c(10, 50, 200))))
add("P3_consensus_sda",     3, compound_approach("consensus", m_sda, expand_grid(nvar = c(20, 50), lambda = c(1, 10))))
add("P3_mfpca_sda",         3, compound_approach("mfpca", m_sda, expand_grid(nvar = c(10, 20), lambda = c(1, 10))))
add("P3_consensus_boruta",  3, compound_approach("consensus", m_boruta_rf, NULL))
add("P3_fpca_boruta",       3, compound_approach("fpca", m_boruta_rf, NULL))

# Phase 4: fully functional models
add("P4_eig10_fdboost",  4, compound_approach("eig10", \(a, b, c, p, cl) m_fdboost_ovr(a, b, c, p, cl, n_curves = 10), NULL))
add("P4_eig10_fknn",     4, compound_approach("eig10", m_fknn, NULL))
add("P4_activity_fknn",  4, compound_approach("activity", m_fknn, NULL))
add("P4_activity_pfr",   4, compound_approach("activity", m_pfr_ovr, NULL))

# Phase 5: signature-level reference and hybrids
add("P5_signature_rf",            5, signature_approach(NULL))
add("P5_hybrid_sig_mfpca",        5, signature_approach("mfpca"))
add("P5_hybrid_sig_hill",         5, signature_approach("hill"))
add("P5_hybrid_sig_mfpca_hill",   5, signature_approach(c("mfpca", "hill")))

pattern <- if (length(args) > 1) args[2] else NULL   # optional: run only matching configurations
if (!is.null(pattern)) cfg <- cfg[grepl(pattern, names(cfg))]
say("%d configurations", length(cfg))

# ---- run all configurations in parallel (each cached by name) ------------------------------
ord <- order(-grepl("sda|boruta|fdboost|glmnet|grpnet|sparsegl|P5", names(cfg)))   # slow ones first
res <- mclapply(cfg[ord], \(c) {
  t0 <- Sys.time()
  out <- tryCatch(run_cv(c$name, c$fn, ctx, n_repeat = n_repeat, cores = 1),
                  error = \(e) { say("FAILED %s: %s", c$name, conditionMessage(e)); NULL })
  if (!is.null(out)) say("done %-34s %6.0fs", c$name, as.numeric(Sys.time() - t0, units = "secs"))
  out
}, mc.cores = FDA$n_cores, mc.preschedule = FALSE)

oof <- bind_rows(compact(res)) |> left_join(map_dfr(cfg, \(c) tibble(approach = c$name, phase = c$phase)), by = "approach")
saveRDS(oof, file.path(FDA$results_dir, sprintf("oof_all_r%d.rds", n_repeat)))

# per-fold scores too (with one repeat, folds are the only replication)
splits <- fda_splits(ctx$train, n_repeat)
fold_of <- imap_dfr(splits, \(s, r) mutate(s, rep = r))
scores <- score_cv(oof, ctx) |> left_join(distinct(oof, approach, phase), by = "approach")
fold_scores <- oof |>
  nest(.by = c(approach, rep, fold)) |>
  mutate(m = map(data, \(d) fda_metrics(as.matrix(d[, ctx$classes]), ctx$y[match(d$compound, ctx$cmp)], ctx$classes))) |>
  select(-data) |> unnest(m)
saveRDS(list(scores = scores, fold_scores = fold_scores),
        file.path(FDA$results_dir, sprintf("scores_r%d.rds", n_repeat)))
summary_tbl <- compare_cv(scores, "P5_signature_rf") |> left_join(distinct(oof, approach, phase), by = "approach")
write_csv(summary_tbl, file.path(FDA$results_dir, sprintf("summary_r%d.csv", n_repeat)))
say("best: %s", paste(head(sprintf("%s=%.3f", summary_tbl$approach, summary_tbl$macro_f1), 5), collapse = "; "))

if (!is.null(pattern)) { say("subset run: skipping stability selection and final refits"); quit(save = "no") }

# ---- E7: stability selection (stabs) on all training compounds, consensus features --------
stab_file <- file.path(FDA$results_dir, "stability_selection.rds")
if (!file.exists(stab_file)) {
  Xc <- R$mats$consensus[ctx$cmp, grep("^cns_", colnames(R$mats$consensus))]
  fitfun <- function(x, y, q, ...) {            # multinomial grouped lasso: first q variables to enter
    y <- droplevels(factor(y)); Y <- model.matrix(~ y - 1)
    fit <- glmnet::glmnet(x, Y, family = "multinomial", type.multinomial = "grouped", alpha = 1,
                          nlambda = 100, lambda.min.ratio = 0.01)
    nz  <- sapply(seq_along(fit$lambda), \(j) rowSums(abs(do.call(cbind, lapply(fit$beta, \(b) b[, j]))) > 0) > 0)
    cnt <- colSums(nz); j <- max(which(cnt <= q))
    list(selected = nz[, j], path = nz[, seq_len(j), drop = FALSE])
  }
  set.seed(2026)
  st <- stabs::stabsel(Xc, as.numeric(ctx$y), fitfun = fitfun, q = 30, cutoff = 0.75,
                       sampling.type = "SS", B = 50)
  probe <- sub("^cns_", "", names(st$max))
  sym <- tryCatch({ suppressMessages(requireNamespace("hgu133a.db"))
    unlist(lapply(AnnotationDbi::mget(probe, hgu133a.db::hgu133aSYMBOL, ifnotfound = NA), `[`, 1)) },
    error = \(e) rep(NA_character_, length(probe)))
  stab <- tibble(probe = probe, symbol = sym, selection_prob = as.numeric(st$max)) |>
    arrange(desc(selection_prob)) |>
    mutate(stable = selection_prob >= 0.75)
  # which class each stable gene points to: class with the largest mean consensus z
  cls_mean <- rowsum(Xc, as.character(ctx$y)) / as.vector(table(as.character(ctx$y)))
  stab <- stab |> mutate(top_class = rownames(cls_mean)[apply(abs(cls_mean[, paste0("cns_", probe), drop = FALSE]), 2, which.max)],
                         direction = sign(sapply(seq_along(probe), \(i) cls_mean[top_class[i], paste0("cns_", probe[i])])))
  attr(stab, "pfer_bound") <- st$PFER
  saveRDS(list(table = stab, stabsel = st), stab_file)
  say("stability selection: %d stable probes (cutoff 0.75, q = 30)", sum(stab$stable))
}

# ---- final refits and test submissions --------------------------------------------------------
final_names <- unique(c(summary_tbl$approach[1],
                        summary_tbl |> filter(phase %in% 1:4) |> slice_head(n = 1) |> pull(approach),
                        "P5_hybrid_sig_mfpca_hill"))
im_all <- fda_group_folds(tibble(compound = ctx$cmp, moa = as.character(ctx$y)), 3, seed = 7)
inner_all <- im_all$fold[match(ctx$cmp, im_all$compound)]
test_cmp <- dimnames(ctx$arr_test)[[1]]
for (nm in final_names) {
  P <- cfg[[nm]]$fn(ctx$cmp, test_cmp, ctx, inner_all)
  out <- sprintf("results/submission_fda_%s.csv", nm)
  write_csv(as_tibble(P, rownames = "compound"), out)
  say("wrote %s (%d compounds)", out, nrow(P))
}
say("finished")
