# Phases 2-4: classifiers, embedded selection and functional models, each with inner-CV tuning.
# Requires R/fda_common.R. All functions return a probability matrix [test rows x all classes].
#
# A model is a function  fp(Xtr, ytr, Xte, params) -> padded prob matrix, or a list of them (a
# regularisation path). tune_fit() picks the params (and path position) with the lowest inner-CV
# log-loss, then refits on the whole training fold.

softmax_rows <- function(S, tau = 0.1) {
  P <- exp((S - apply(S, 1, max)) / tau); P / rowSums(P)
}
log_loss_cls <- function(P, y) {
  P <- P / rowSums(P)
  -mean(log(pmax(P[cbind(seq_along(y), match(as.character(y), colnames(P)))], 1e-6)))
}
pad_to <- function(P, lv, classes, rn) {
  out <- matrix(0, nrow(P), length(classes), dimnames = list(rn, classes))
  out[, lv] <- P; out
}

# ---- supervised filter: limma moderated F (inside the fold only) -------------------------
limma_rank <- function(X, y) {
  y <- droplevels(y)
  fit <- limma::lmFit(t(X), model.matrix(~ y))
  fit <- limma::eBayes(fit[, -1])
  order(-fit$F)
}
select_cols <- function(X, y, k) {
  if (is.null(k) || is.infinite(k) || k >= ncol(X)) return(seq_len(ncol(X)))
  limma_rank(X, y)[seq_len(k)]
}

# ---- generic inner-CV tuner ----------------------------------------------------------------
tune_fit <- function(fp, grid, Xtr, ytr, Xte, inner) {
  if (is.null(grid) || nrow(grid) == 0) grid <- tibble(.dummy = 0)
  folds <- sort(unique(inner))
  need  <- nrow(grid) > 1 || TRUE                      # paths always need tuning
  losses <- map(seq_len(nrow(grid)), \(g) {
    L <- map(folds, \(f) {
      it <- inner != f
      out <- fp(Xtr[it, , drop = FALSE], ytr[it], Xtr[!it, , drop = FALSE], as.list(grid[g, ]))
      if (is.matrix(out)) out <- list(out)
      map_dbl(out, \(P) log_loss_cls(P, ytr[!it])) * sum(!it)
    })
    n <- min(lengths(L))
    Reduce(`+`, map(L, \(l) l[seq_len(n)])) / length(ytr)
  })
  best_g <- which.min(map_dbl(losses, min))
  best_e <- which.min(losses[[best_g]])
  out <- fp(Xtr, ytr, Xte, as.list(grid[best_g, ]))
  P <- if (is.matrix(out)) out else out[[min(best_e, length(out))]]
  attr(P, "params") <- c(as.list(grid[best_g, ]), path_index = best_e)
  P
}

# ---- classifiers (Phase 2) ---------------------------------------------------------------
m_glmnet <- function(Xtr, ytr, Xte, p, classes) {
  cols <- select_cols(Xtr, ytr, p$k); y <- droplevels(ytr)
  Y <- model.matrix(~ y - 1); colnames(Y) <- levels(y)
  fit <- glmnet::glmnet(Xtr[, cols, drop = FALSE], Y, family = "multinomial",
                        type.multinomial = "grouped", alpha = 0.5,
                        weights = fda_class_weights(y), nlambda = 25, lambda.min.ratio = 0.05)
  A <- predict(fit, Xte[, cols, drop = FALSE], type = "response")
  map(seq_len(dim(A)[3]), \(j) pad_to(matrix(A[, , j], nrow(Xte)), levels(y), classes, rownames(Xte)))
}
m_rf <- function(Xtr, ytr, Xte, p, classes) {
  cols <- select_cols(Xtr, ytr, p$k); y <- droplevels(ytr)
  fit <- ranger::ranger(x = Xtr[, cols, drop = FALSE], y = y, probability = TRUE, num.trees = 1000,
                        min.node.size = 2, case.weights = fda_class_weights(y),
                        num.threads = 1, seed = 1)
  P <- predict(fit, Xte[, cols, drop = FALSE], num.threads = 1)$predictions[, levels(y), drop = FALSE]
  pad_to(P, levels(y), classes, rownames(Xte))
}
m_svm <- function(Xtr, ytr, Xte, p, classes) {         # linear SVM; Platt probabilities
  cols <- select_cols(Xtr, ytr, p$k); y <- droplevels(ytr)
  fit <- e1071::svm(Xtr[, cols, drop = FALSE], y, kernel = "linear", cost = p$cost,
                    probability = TRUE, scale = TRUE)
  P <- attr(predict(fit, Xte[, cols, drop = FALSE], probability = TRUE), "probabilities")
  pad_to(P[, levels(y), drop = FALSE], levels(y), classes, rownames(Xte))
}
m_knn <- function(Xtr, ytr, Xte, p, classes) {         # correlation kNN on standardised features
  cols <- select_cols(Xtr, ytr, p$k); y <- droplevels(ytr)
  mu <- colMeans(Xtr[, cols, drop = FALSE]); s <- apply(Xtr[, cols, drop = FALSE], 2, sd); s[s == 0] <- 1
  Ztr <- scale(Xtr[, cols, drop = FALSE], mu, s); Zte <- scale(Xte[, cols, drop = FALSE], mu, s)
  Sim <- cor(t(Zte), t(Ztr))
  P <- t(apply(Sim, 1, \(r) {
    nn <- order(-r)[seq_len(p$nn)]
    v <- tapply(pmax(r[nn], 0) + 1e-3, y[nn], sum); v[is.na(v)] <- 0
    (v + 0.01) / sum(v + 0.01)
  }))
  pad_to(P[, levels(y), drop = FALSE], levels(y), classes, rownames(Xte))
}
m_pam <- function(Xtr, ytr, Xte, p, classes) {         # nearest shrunken centroids (embedded selection)
  y <- droplevels(ytr); K <- nlevels(y)
  fit <- quietly_pamr(pamr::pamr.train(list(x = t(Xtr), y = y), prior = rep(1 / K, K), n.threshold = 20))
  map(fit$threshold[-length(fit$threshold)], \(th) {
    P <- pamr::pamr.predict(fit, t(Xte), threshold = th, type = "posterior")
    pad_to(matrix(P, nrow(Xte)), levels(y), classes, rownames(Xte))
  })
}
quietly_pamr <- function(expr) { utils::capture.output(r <- expr); r }
m_plsda <- function(Xtr, ytr, Xte, p, classes) {
  cols <- select_cols(Xtr, ytr, p$k); y <- droplevels(ytr)
  nc <- min(p$ncomp, nlevels(y) - 1)
  fit <- mixOmics::plsda(Xtr[, cols, drop = FALSE], y, ncomp = nc, scale = TRUE)
  S <- predict(fit, Xte[, cols, drop = FALSE])$predict[, , nc]
  pad_to(softmax_rows(matrix(S, nrow(Xte)), 0.1), levels(y), classes, rownames(Xte))
}

# ---- embedded selection (Phase 3) --------------------------------------------------------
m_splsda <- function(Xtr, ytr, Xte, p, classes) {
  y <- droplevels(ytr); nc <- min(p$ncomp, nlevels(y) - 1)
  fit <- mixOmics::splsda(Xtr, y, ncomp = nc, keepX = rep(min(p$keepX, ncol(Xtr)), nc), scale = TRUE)
  S <- predict(fit, Xte)$predict[, , nc]
  pad_to(softmax_rows(matrix(S, nrow(Xte)), 0.1), levels(y), classes, rownames(Xte))
}
m_sda <- function(Xtr, ytr, Xte, p, classes) {         # sparse LDA (sparseLDA)
  y <- droplevels(ytr)
  mu <- colMeans(Xtr); s <- apply(Xtr, 2, sd); s[s == 0] <- 1
  Ztr <- scale(Xtr, mu, s); Zte <- scale(Xte, mu, s)
  Y <- model.matrix(~ y - 1); colnames(Y) <- levels(y)
  # ridge lambda >= 1 is required: with 1-2 compounds per class the unpenalised discriminant
  # variates are constant within classes and lda() fails
  fit <- sparseLDA::sda(Ztr, Y, lambda = p$lambda, stop = -min(p$nvar, ncol(Xtr)), maxIte = 30, trace = FALSE)
  P <- predict(fit, Zte)$posterior
  pad_to(P[, levels(y), drop = FALSE], levels(y), classes, rownames(Xte))
}
gene_groups <- function(cols) as.integer(factor(sub("^[a-z0-9]+_", "", cols),
                                                levels = unique(sub("^[a-z0-9]+_", "", cols))))
m_grpnet <- function(Xtr, ytr, Xte, p, classes) {      # multinomial group lasso, genes as groups
  y <- droplevels(ytr)
  fit <- grpnet::grpnet(Xtr, y, group = gene_groups(colnames(Xtr)), family = "multinomial",
                        alpha = 1, weights = fda_class_weights(y), nlambda = 20, lambda.min.ratio = 0.05)
  A <- predict(fit, newx = Xte, type = "response")
  map(seq_len(dim(A)[3]), \(j) pad_to(matrix(A[, , j], nrow(Xte)), levels(y), classes, rownames(Xte)))
}
m_sparsegl <- function(Xtr, ytr, Xte, p, classes) {    # sparse group lasso, one-vs-rest
  y <- droplevels(ytr); g <- gene_groups(colnames(Xtr)); L <- 15
  per_class <- map(levels(y), \(cl) {
    yb <- as.numeric(y == cl)
    fit <- tryCatch(sparsegl::sparsegl(Xtr, yb, group = g, family = "binomial", asparse = 0.05,
                                       nlambda = L, lambda.factor = 0.05),
                    error = \(e) NULL)
    if (is.null(fit)) return(matrix(mean(yb), nrow(Xte), L))
    pr <- predict(fit, Xte, type = "response")
    pr[, pmin(seq_len(L), ncol(pr)), drop = FALSE]
  })
  map(seq_len(L), \(l) {
    P <- sapply(per_class, \(m) m[, l]); P <- matrix(P, nrow(Xte))
    pad_to(P / rowSums(P), levels(y), classes, rownames(Xte))
  })
}
m_boruta_rf <- function(Xtr, ytr, Xte, p, classes) {
  y <- droplevels(ytr)
  b <- Boruta::Boruta(Xtr, y, maxRuns = 60, doTrace = 0, num.threads = 1)
  keep <- Boruta::getSelectedAttributes(b, withTentative = TRUE)
  if (length(keep) < 5) keep <- names(sort(apply(b$ImpHistory[, colnames(Xtr)], 2, median, na.rm = TRUE),
                                           decreasing = TRUE))[1:50]
  P <- m_rf(Xtr[, keep, drop = FALSE], y, Xte[, keep, drop = FALSE], list(k = Inf), classes)
  attr(P, "n_selected") <- length(keep)
  P
}

# ---- fully functional models (Phase 4) ---------------------------------------------------
# X here is a matrix of curves concatenated per compound: [compound x (n_curves * 6)].
m_fknn <- function(Xtr, ytr, Xte, p, classes) {        # fda.usc functional kNN (L2 semimetric)
  y <- droplevels(ytr)
  fd_tr <- fda.usc::fdata(Xtr, argvals = seq_len(ncol(Xtr)))
  fd_te <- fda.usc::fdata(Xte, argvals = seq_len(ncol(Xte)))
  fit <- fda.usc::classif.knn(y, fd_tr, knn = c(1, 3, 5, 7))
  P <- predict(fit, fd_te, type = "probs")$prob.group
  pad_to(matrix(P[, levels(y), drop = FALSE], nrow(Xte)), levels(y), classes, rownames(Xte))
}
m_pfr_ovr <- function(Xtr, ytr, Xte, p, classes) {     # refund::pfr, penalised functional GLM, one-vs-rest
  y <- droplevels(ytr); ld <- FDA$ld
  P <- sapply(levels(y), \(cl) {
    dtr <- list(yb = as.numeric(y == cl), A = Xtr)
    form <- yb ~ lf(A, argvals = ld, k = 4, bs = "ps")    # pfr needs lf() visible to the formula
    environment(form) <- list2env(list(lf = refund::lf, ld = ld), parent = environment())
    fit <- tryCatch(suppressWarnings(refund::pfr(form, family = binomial(), data = dtr, method = "REML")),
                    error = \(e) NULL)
    if (is.null(fit)) return(rep(mean(dtr$yb), nrow(Xte)))
    as.numeric(predict(fit, newdata = list(A = Xte), type = "response"))
  })
  P <- matrix(P, nrow(Xte)); P <- P / rowSums(P)
  pad_to(P, levels(y), classes, rownames(Xte))
}
m_fdboost_ovr <- function(Xtr, ytr, Xte, p, classes, n_curves) {   # FDboost, bsignal per eigengene curve
  y <- droplevels(ytr); s <- FDA$ld; mstops <- c(25, 50, 100, 200)
  split_curves <- \(X) setNames(lapply(seq_len(n_curves), \(j) X[, (j - 1) * 6 + 1:6, drop = FALSE]),
                                paste0("E", seq_len(n_curves)))
  ctr <- split_curves(Xtr); cte <- split_curves(Xte)
  form <- as.formula(paste("yb ~", paste(sprintf("bsignal(%s, s = s, df = 2, knots = 3)", names(ctr)),
                                         collapse = " + ")))
  per_class <- map(levels(y), \(cl) {
    yb <- factor(ifelse(y == cl, "yes", "no"), levels = c("no", "yes"))
    fit <- tryCatch(suppressMessages(suppressWarnings(FDboost::FDboost(form, timeformula = NULL,
                        data = c(list(yb = yb, s = s), ctr), family = mboost::Binomial(),
                        control = mboost::boost_control(mstop = max(mstops), nu = 0.1)))),
                    error = \(e) NULL)
    if (is.null(fit)) return(matrix(mean(yb == "yes"), nrow(Xte), length(mstops)))
    sapply(mstops, \(m) as.numeric(predict(fit[m], newdata = c(list(s = s), cte), type = "response")))
  })
  map(seq_along(mstops), \(i) {
    P <- matrix(sapply(per_class, \(m) matrix(m, nrow(Xte))[, i]), nrow(Xte))
    pad_to(P / rowSums(P), levels(y), classes, rownames(Xte))
  })
}

# ---- gradient boosting (xgboost) -----------------------------------------------------------
# Multiclass softprob with balanced class weights. Returns a path over the number of rounds, so
# tune_fit() picks nrounds (and k) by inner-CV log-loss. Small trees and strong row/column
# subsampling, because there are only ~65 training compounds per fold.
m_xgb <- function(Xtr, ytr, Xte, p, classes, rounds = c(25, 50, 100, 200, 400)) {
  cols <- select_cols(Xtr, ytr, p$k); y <- droplevels(ytr); K <- nlevels(y)
  d <- xgboost::xgb.DMatrix(Xtr[, cols, drop = FALSE], label = as.integer(y) - 1,
                            weight = fda_class_weights(y))
  prm <- list(objective = "multi:softprob", num_class = K, eta = 0.05, max_depth = 3,
              min_child_weight = 1, subsample = 0.8, colsample_bytree = 0.3,
              eval_metric = "mlogloss", nthread = 1, seed = 1)
  set.seed(1)
  fit <- xgboost::xgb.train(prm, d, nrounds = max(rounds), verbose = 0)
  dte <- xgboost::xgb.DMatrix(Xte[, cols, drop = FALSE])
  map(rounds, \(r) {
    P <- predict(fit, dte, iterationrange = c(1, r))
    if (is.null(dim(P))) P <- matrix(P, ncol = K, byrow = TRUE)
    pad_to(matrix(P, ncol = K), levels(y), classes, rownames(Xte))
  })
}

# ---- functional PLS-DA (Preda & Saporta 2005) ------------------------------------------------
# X holds every gene's curve on the 6 equally spaced log-dose points, gene-major (unfold_curves).
# On an equally spaced grid the L2 inner product of curves is (spacing x) the dot product of the
# point values, so PLS on the unscaled, centred curve values is functional PLS: each PLS weight is
# a set of weight functions w_g(dose), one per gene. Genes are pre-filtered as whole curves:
# limma F on each gene's mean over doses (training fold only), keeping all 6 doses of the top k.
m_fpls <- function(Xtr, ytr, Xte, p, classes, n_dose = 6) {
  y <- droplevels(ytr); G <- ncol(Xtr) / n_dose
  gid <- rep(seq_len(G), each = n_dose)
  cols <- if (is.infinite(p$k) || p$k >= G) seq_len(ncol(Xtr)) else {
    lvl <- sapply(seq_len(G), \(g) rowMeans(Xtr[, gid == g, drop = FALSE]))
    which(gid %in% limma_rank(lvl, y)[seq_len(p$k)])
  }
  nc <- min(p$ncomp, nlevels(y) - 1)
  fit <- mixOmics::plsda(Xtr[, cols, drop = FALSE], y, ncomp = nc, scale = FALSE)
  S <- predict(fit, Xte[, cols, drop = FALSE])$predict[, , nc]
  pad_to(softmax_rows(matrix(S, nrow(Xte)), 0.1), levels(y), classes, rownames(Xte))
}
