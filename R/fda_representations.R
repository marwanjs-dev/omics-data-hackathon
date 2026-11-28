# Phase 1: functional representations (unsupervised; fitted on unlabeled + training X, no labels).
# Each builder returns a matrix [compounds x features] with rows for train AND test compounds,
# so the same matrix serves CV (train rows) and the final submission (test rows).
# Requires R/fda_common.R. See ANALYSIS_PLAN_FDA.md, Phase 1 (R1-R6).

# fda functions are called with fda:: (attaching fda loads MASS, which masks dplyr::select)

.all_arr <- function(ctx) {                    # train + test (+ unlabeled for fitting) arrays, filled
  list(fit = fda_fill(abind_first(ctx$arr_unl, ctx$arr_train)),
       use = fda_fill(abind_first(ctx$arr_train, ctx$arr_test)))
}
abind_first <- function(a, b) {
  out <- array(NA_real_, c(dim(a)[1] + dim(b)[1], dim(a)[2], dim(a)[3]),
               dimnames = list(c(dimnames(a)[[1]], dimnames(b)[[1]]), dimnames(a)[[2]], dimnames(a)[[3]]))
  out[seq_len(dim(a)[1]), , ] <- a
  out[dim(a)[1] + seq_len(dim(b)[1]), , ] <- b
  out
}
curves_of <- function(arr) {                   # (compound x probe) x 6 matrix of curves
  do.call(rbind, lapply(seq_len(dim(arr)[1]), \(i) t(arr[i, , ])))
}

# ---- consensus (reference representation) -------------------------------------------------
rep_consensus <- function(ctx) {
  arr <- abind_first(ctx$arr_train, ctx$arr_test)
  act <- fda_activity(arr)
  cns <- t(sapply(seq_len(dim(arr)[1]), \(i) {
    o <- !is.na(act[i, ]); w <- expm1(act[i, o]) + 1
    colSums(arr[i, o, , drop = FALSE][1, , ] * w) / sum(w)
  }))
  colnames(cns) <- paste0("cns_", dimnames(arr)[[3]])
  pot <- t(apply(act, 1, \(a) approx(seq_along(a), a, xout = seq_along(a), rule = 2)$y))
  colnames(pot) <- paste0("pot_d", 1:6)
  out <- cbind(cns, pot); rownames(out) <- dimnames(arr)[[1]]
  out
}

# ---- R1 + R2: B-spline smoothing, then pooled FPCA (fda::pca.fd) ----------------------------
# Cubic B-splines (5 basis functions) with a 2nd-derivative roughness penalty; lambda by pooled GCV.
# Harmonics from pca.fd on a 50,000-curve subsample of unlabeled curves; scores for every curve
# are inner products with the harmonics (exact for the B-spline representation).
fit_fpca_pooled <- function(fit_curves, nharm = 3, nbasis = 5, n_sub = 50000, seed = 1) {
  ld <- FDA$ld
  basis <- fda::create.bspline.basis(range(ld), nbasis = nbasis, norder = 4)
  set.seed(seed)
  sub <- fit_curves[sample.int(nrow(fit_curves), min(n_sub, nrow(fit_curves))), ]
  lambdas <- 10^seq(-5, 3, by = 0.5)
  gcv <- sapply(lambdas, \(l) mean(fda::smooth.basis(ld, t(sub), fda::fdPar(basis, 2, l))$gcv))
  lambda <- lambdas[which.min(gcv)]
  sm  <- fda::smooth.basis(ld, t(sub), fda::fdPar(basis, 2, lambda))
  pca <- fda::pca.fd(sm$fd, nharm = nharm, centerfns = TRUE)
  list(basis = basis, lambda = lambda, gcv = tibble(lambda = lambdas, gcv = gcv),
       y2c = sm$y2cMap,                                  # nbasis x 6: curve values -> coefficients
       mean_coef = as.vector(pca$meanfd$coefs),
       harm_coef = pca$harmonics$coefs,                  # nbasis x nharm
       J = fda::inprod(basis, basis), varprop = pca$varprop, pca = pca)
}
score_fpca <- function(f, curves) {                      # curves: n x 6 -> n x nharm scores
  C <- curves %*% t(f$y2c)                               # n x nbasis smoothed coefficients
  sweep(C, 2, f$mean_coef) %*% f$J %*% f$harm_coef
}
rep_fpca_pooled <- function(ctx, f = NULL) {
  a <- .all_arr(ctx)
  if (is.null(f)) f <- fit_fpca_pooled(curves_of(a$fit))
  S <- score_fpca(f, curves_of(a$use))                   # (compound x probe) x 3
  n_c <- dim(a$use)[1]; p <- dim(a$use)[3]
  out <- do.call(cbind, lapply(seq_len(ncol(S)), \(k) matrix(S[, k], n_c, p, byrow = TRUE)))
  colnames(out) <- paste0(rep(paste0("fpc", seq_len(ncol(S)), "_"), each = p), dimnames(a$use)[[3]])
  rownames(out) <- dimnames(a$use)[[1]]
  attr(out, "fit") <- f
  out
}

# ---- R3: multivariate FPCA (Happ & Greven), two-stage ----------------------------------------
# (a) gene-space PCA on unlabeled + training signatures -> n_eig eigengenes;
# (b) each compound = n_eig eigengene curves over log-dose; univariate FPCA (k_uni per element)
#     then PCA of the concatenated univariate scores = MFPCA with uFPCA expansions.
fit_mfpca <- function(fit_arr, n_eig = 30, k_uni = 3, M = 30) {
  sig <- do.call(rbind, lapply(seq_len(dim(fit_arr)[1]), \(i) fit_arr[i, , ]))   # (compound x dose) x probe
  gp  <- prcomp(sig, center = TRUE, scale. = FALSE, rank. = n_eig)
  eig_curves <- function(arr) {                          # list over eigengenes of compound x 6 matrices
    E <- lapply(seq_len(dim(arr)[1]), \(i) sweep(arr[i, , ], 2, gp$center) %*% gp$rotation)
    lapply(seq_len(n_eig), \(j) t(sapply(E, \(e) e[, j])))
  }
  Ef  <- eig_curves(fit_arr)
  uni <- lapply(Ef, \(Y) { mu <- colMeans(Y); e <- eigen(cov(Y), symmetric = TRUE)
                           list(mu = mu, phi = e$vectors[, 1:k_uni], var = e$values) })
  Z   <- do.call(cbind, Map(\(Y, u) sweep(Y, 2, u$mu) %*% u$phi, Ef, uni))
  mz  <- colMeans(Z)
  em  <- eigen(cov(Z), symmetric = TRUE)
  list(gp = gp, uni = uni, eig_curves = eig_curves, mz = mz, V = em$vectors[, 1:M],
       values = em$values, varprop = em$values / sum(em$values), gene_varprop = gp$sdev[1:n_eig]^2 / sum(gp$sdev^2),
       n_eig = n_eig, k_uni = k_uni, M = M)
}
score_mfpca <- function(f, arr) {
  E <- f$eig_curves(arr)
  Z <- do.call(cbind, Map(\(Y, u) sweep(Y, 2, u$mu) %*% u$phi, E, f$uni))
  S <- sweep(Z, 2, f$mz) %*% f$V
  colnames(S) <- paste0("mfpc", seq_len(ncol(S))); rownames(S) <- dimnames(arr)[[1]]
  S
}
rep_mfpca <- function(ctx, f = NULL, ...) {
  a <- .all_arr(ctx)
  if (is.null(f)) f <- fit_mfpca(a$fit, ...)
  out <- score_mfpca(f, a$use); attr(out, "fit") <- f
  out
}
# Eigengene curves (for functional classifiers / FDboost): list over eigengenes of compound x 6
eigengene_curves <- function(ctx, f) { a <- .all_arr(ctx); E <- f$eig_curves(a$use)
  lapply(E, \(m) { rownames(m) <- dimnames(a$use)[[1]]; m }) }

# ---- R5: shift registration on log-dose (potency alignment) -----------------------------------
# Each compound's activity curve is shifted by delta in [-max_shift, max_shift] log10 units to best
# match the mean activity curve (least squares on a fine grid); its gene curves are then
# re-evaluated at ld + delta (natural spline, constant beyond the measured range) and re-scored
# with the pooled FPCA basis.
fit_registration <- function(ctx, max_shift = 1) {
  a <- .all_arr(ctx)
  act_fit <- fda_activity(a$fit); act_use <- fda_activity(a$use)
  ld <- FDA$ld; grid <- seq(min(ld), max(ld), length.out = 60)
  ev <- \(y, x) { f <- splinefun(ld, y, method = "natural"); f(pmin(pmax(x, min(ld)), max(ld))) }
  # Register the *shape*: centre and scale each curve so that level/amplitude cannot drive the shift.
  stdz <- \(v) (v - mean(v)) / sd(v)
  fill <- \(y) approx(ld[!is.na(y)], y[!is.na(y)], xout = ld, rule = 2)$y
  target <- stdz(ev(colMeans(act_fit), grid))
  amp    <- apply(act_use, 1, \(y) sd(fill(y)))
  min_amp <- quantile(apply(act_fit, 1, \(y) sd(fill(y))), 0.25)   # flat curves: shape undefined
  shifts <- sapply(seq_len(nrow(act_use)), \(i) {
    if (amp[i] < min_amp) return(0)
    y <- fill(act_use[i, ])
    optimize(\(d) sum((stdz(ev(y, grid + d)) - target)^2), c(-max_shift, max_shift))$minimum
  })
  names(shifts) <- rownames(act_use)
  list(shifts = shifts, ev = ev, min_amp = min_amp)
}
rep_registered <- function(ctx, fpca_fit, reg = NULL) {
  a <- .all_arr(ctx)
  if (is.null(reg)) reg <- fit_registration(ctx)
  arr <- a$use
  for (i in seq_len(dim(arr)[1])) {
    d <- reg$shifts[i]
    arr[i, , ] <- apply(a$use[i, , ], 2, \(y) reg$ev(y, FDA$ld + d))
  }
  S <- score_fpca(fpca_fit, curves_of(arr))
  n_c <- dim(arr)[1]; p <- dim(arr)[3]
  out <- do.call(cbind, lapply(seq_len(ncol(S)), \(k) matrix(S[, k], n_c, p, byrow = TRUE)))
  colnames(out) <- paste0(rep(paste0("rfpc", seq_len(ncol(S)), "_"), each = p), dimnames(arr)[[3]])
  rownames(out) <- dimnames(arr)[[1]]
  attr(out, "shifts") <- reg$shifts
  out
}

# ---- R6: Hill (4-parameter log-logistic) fit of the activity curve ---------------------------
rep_hill <- function(ctx) {
  a <- .all_arr(ctx); act <- fda_activity(a$use)
  fit1 <- function(y) {
    df <- tibble(dose = FDA$doses, y = y) |> filter(!is.na(y))
    m <- tryCatch(suppressWarnings(drc::drm(y ~ dose, data = df,
                    fct = drc::LL.4(names = c("slope", "bottom", "top", "ec50")))),
                  error = \(e) NULL)
    if (is.null(m)) return(c(slope = NA, bottom = NA, top = NA, log_ec50 = NA, ok = 0))
    cf <- coef(m)
    c(slope = unname(cf[1]), bottom = unname(cf[2]), top = unname(cf[3]),
      log_ec50 = log10(max(unname(cf[4]), 1e-6)), ok = 1)
  }
  H <- t(apply(act, 1, fit1))
  # clip to the measured range / sane values; impute failed fits by column medians (label-free)
  H[, "log_ec50"] <- pmin(pmax(H[, "log_ec50"], log10(0.01)), log10(30))
  H[, "slope"]    <- pmin(pmax(H[, "slope"], -10), 10)
  top_max <- log1p(978)                                   # activity cannot exceed log(1 + 978)
  H[, "bottom"]   <- pmin(pmax(H[, "bottom"], 0), top_max)
  H[, "top"]      <- pmin(pmax(H[, "top"], 0), top_max)
  for (j in 1:4) H[is.na(H[, j]), j] <- median(H[, j], na.rm = TRUE)
  colnames(H) <- paste0("hill_", colnames(H)); rownames(H) <- dimnames(a$use)[[1]]
  H
}

# ---- linear-only curves: level + slope per gene (least squares on the observed doses) -------
# Used by R/fda_linear.R and R/fda_xgb.R. `lvl_*` = line height at the centre of the log-dose grid.
rep_linear <- function(arr) {
  centre <- mean(FDA$ld)
  out <- t(sapply(seq_len(dim(arr)[1]), \(i) {
    o  <- !is.na(arr[i, , 1]); x <- FDA$ld[o] - mean(FDA$ld[o])
    Y  <- arr[i, o, ]                                         # doses x genes
    slope <- colSums(x * Y) / sum(x^2)
    level <- colMeans(Y) + slope * (centre - mean(FDA$ld[o]))  # level at the grid centre
    c(level, slope)
  }))
  g <- dimnames(arr)[[3]]
  dimnames(out) <- list(dimnames(arr)[[1]], c(paste0("lvl_", g), paste0("slp_", g)))
  out
}

# ---- PACE: per-gene FPCA with measurement error and conditional-expectation scores ---------
# Yao, Mueller & Wang (2005), via fdapace. Fitted separately for each gene on all compounds
# (unlabeled + train + test; unsupervised, no labels used). Missing doses are left missing:
# the CE scores and fitted curves use only the observed doses (dataType "DenseWithMV").
# Returns CE scores (compound x K*genes), the denoised curves mu + Phi xi (compound x 6 x genes),
# per-gene eigenfunctions phi (genes x 6 x K) and mean curves mu (genes x 6), and per-gene noise
# variance sigma2 and eigenvalues. fdapace eigenvalues are for the integral operator on log10 dose
# (grid spacing 0.477), so lambda / 0.477 is on the same per-point scale as sigma2.
rep_pace <- function(ctx, K = 3, cores = FDA$n_cores) {
  arr <- abind_first(abind_first(ctx$arr_unl, ctx$arr_train), ctx$arr_test)
  keep <- c(dimnames(ctx$arr_train)[[1]], dimnames(ctx$arr_test)[[1]])
  obs <- lapply(seq_len(dim(arr)[1]), \(i) !is.na(arr[i, , 1]))
  Lt  <- lapply(obs, \(o) FDA$ld[o])
  fits <- parallel::mclapply(seq_len(dim(arr)[3]), \(g) {
    Ly <- lapply(seq_along(obs), \(i) arr[i, obs[[i]], g])
    pace_fit <- \(sel) suppressWarnings(fdapace::FPCA(Ly, Lt, c(list(
      dataType = "DenseWithMV", error = TRUE, methodXi = "CE", nRegGrid = 6, usergrid = TRUE,
      verbose = FALSE), sel)))
    # Fallback for a gene with fewer than K positive components: keep what exists, pad with 0
    f <- tryCatch(pace_fit(list(methodSelectK = K)),
                  error = \(e) pace_fit(list(methodSelectK = "FVE", FVEthreshold = 0.99999, maxK = K)))
    k  <- min(K, ncol(f$xiEst))
    xi <- cbind(f$xiEst[, seq_len(k), drop = FALSE], matrix(0, nrow(f$xiEst), K - k))
    fit <- sweep(f$xiEst[, seq_len(k), drop = FALSE] %*% t(f$phi[, seq_len(k), drop = FALSE]),
                 2, f$mu, "+")                                              # n x 6 denoised
    phi <- cbind(f$phi[, seq_len(k), drop = FALSE], matrix(0, nrow(f$phi), K - k))
    list(xi = xi, fit = fit, sigma2 = f$sigma2, lambda = c(f$lambda, rep(0, K))[seq_len(K)],
         phi = phi, mu = f$mu, grid = f$workGrid,
         raw_var = sum(apply(arr[, , g], 2, var, na.rm = TRUE)))
  }, mc.cores = cores)
  genes <- dimnames(arr)[[3]]; rows <- match(keep, dimnames(arr)[[1]])
  scores <- do.call(cbind, lapply(seq_len(K), \(k) sapply(fits, \(f) f$xi[rows, k])))
  dimnames(scores) <- list(keep, paste0(rep(paste0("pace", seq_len(K), "_"), each = length(genes)), genes))
  den <- array(NA_real_, c(length(keep), 6, length(genes)), dimnames = list(keep, as.character(FDA$doses), genes))
  for (g in seq_along(genes)) den[, , g] <- fits[[g]]$fit[rows, ]
  stopifnot(all(abs(fits[[1]]$grid - FDA$ld) < 1e-8))     # eigenfunctions live on the 6 doses
  phi <- array(NA_real_, c(length(genes), 6, K), dimnames = list(genes, as.character(FDA$doses), paste0("pace", seq_len(K))))
  for (g in seq_along(genes)) phi[g, , ] <- fits[[g]]$phi
  list(scores = scores, denoised = den, phi = phi,
       mu = t(sapply(fits, "[[", "mu")) |> `dimnames<-`(list(genes, as.character(FDA$doses))),
       gene = tibble(probe = genes, sigma2 = map_dbl(fits, "sigma2"),
                     noise_share = 6 * sigma2 / map_dbl(fits, "raw_var"),
                     lambda1 = map_dbl(fits, \(f) f$lambda[1]), lambda2 = map_dbl(fits, \(f) f$lambda[2]),
                     lambda3 = map_dbl(fits, \(f) f$lambda[3])))
}

# Unfold compound x dose x gene into compound x (gene, dose) columns, gene-major
unfold_curves <- function(arr) {
  X <- do.call(cbind, lapply(seq_len(dim(arr)[3]), \(g) arr[, , g, drop = TRUE]))
  dimnames(X) <- list(dimnames(arr)[[1]],
                      paste0(rep(dimnames(arr)[[3]], each = dim(arr)[2]), "@", dimnames(arr)[[2]]))
  X
}
