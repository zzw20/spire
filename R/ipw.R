#' Apply Inverse Probability Weighting estimator to right-censored covariate data; return coef, cov, se
#' (beta dimension is inferred from S_beta_fun output length)
#'
#' @param y Numeric vector of responses (length n).
#' @param w Numeric vector W = min(C, X) (length n).
#' @param delta 0/1 vector (length n): 1 if X <= C, 0 otherwise.
#' @param z Numeric vector (n) or matrix (n x k) of covariates Z.
#' @param beta_init Numeric initial value for beta (length p, will be validated against S_beta_fun).
#'   vector of length p is created **after** probing S_beta_fun.
#' @param dc_cxz Optional density f_{C|X,Z}(c, x, z_row). If provided (and pr_fun not),
#'   tail prob is integrate(dc_cxz, lower = x, upper = upper).
#' @param pr_fun Optional direct tail-prob function pr(x, z_row) = P(C >= x | x, z).
#'   If supplied, it takes precedence over dc_cxz.
#' @param S_beta_fun Function: S_beta_fun(beta, y_i, x_i, z_row) -> numeric score of length p.
#' @param lower,upper Numeric scalar integration bounds used when dc_cxz is provided.
#'   Defaults are -Inf and Inf; set finite bounds if your support is bounded.
#'
#' @return list with:
#'   - coef : \eqn{\hat\beta} (length p)
#'   - cov  : estimated covariance (p x p)
#'   - se   : standard errors sqrt(diag(cov))
#'   - PSI  : p x n matrix of per-observation scores at \eqn{\hat\beta}
#'   - J_hat: p x p average Jacobian at \eqn{\hat\beta}
#' @export
ipw <- function(y, w, delta, z,
                beta_init = NULL,
                dc_cxz = NULL,
                pr_fun  = NULL,
                S_beta_fun,
                lower = -Inf, upper = Inf) {

  if (!requireNamespace("nleqslv", quietly = TRUE))
    stop("Please install 'nleqslv'.")
  if (!requireNamespace("numDeriv", quietly = TRUE))
    stop("Please install 'numDeriv'.")
  if (!is.function(S_beta_fun))
    stop("S_beta_fun must be a function(beta, y_i, x_i, z_row).")

  n <- length(y)
  stopifnot(is.numeric(y), is.numeric(w), is.numeric(delta))
  stopifnot(length(w) == n, length(delta) == n)

  # Coerce Z to n x k
  if (is.null(dim(z))) {
    z <- matrix(as.numeric(z), nrow = n, ncol = 1)
    if (is.null(colnames(z))) colnames(z) <- "z1"
  } else {
    z <- as.matrix(z)
  }
  stopifnot(nrow(z) == n)
  k <- ncol(z)

  if (any(!delta %in% c(0, 1))) stop("delta must be 0/1.")

  if (is.null(pr_fun) && is.null(dc_cxz))
    stop("Provide either pr_fun or dc_cxz.")

  # ---- Infer p (beta dimension) by probing S_beta_fun on one observation
  i_probe <- which(delta == 1L)[1]
  if (is.na(i_probe)) i_probe <- 1L  # if all censored, still probe with w as x
  z_row_probe <- z[i_probe, , drop = TRUE]

  if (is.null(beta_init)) {
    beta_guess <- rep(0, max(1, 2 + k))
    s_probe <- S_beta_fun(beta_guess, y[i_probe], w[i_probe], z_row_probe)
    if (!is.numeric(s_probe) || length(s_probe) < 1L)
      stop("S_beta_fun must return a non-empty numeric vector.")
    p <- length(s_probe)
    beta_init <- rep(0, p)
  } else {
    s_probe <- S_beta_fun(beta_init, y[i_probe], w[i_probe], z_row_probe)
    if (!is.numeric(s_probe) || length(s_probe) < 1L)
      stop("S_beta_fun must return a non-empty numeric vector.")
    p <- length(s_probe)
    if (length(beta_init) != p)
      stop(sprintf("beta_init length (%d) must match S_beta_fun output length p = %d.", length(beta_init), p))
  }

  # Wrapper to validate S_beta_fun length consistently
  S_beta_chk <- function(beta, y_i, x_i, z_row) {
    s <- S_beta_fun(beta, y_i, x_i, z_row)
    if (!is.numeric(s))
      stop("S_beta_fun must return a numeric vector.")
    if (length(s) != p)
      stop(sprintf("S_beta_fun must return length %d consistently; got %d.", p, length(s)))
    s
  }

  # ---- helper: tail probability pr_i = P(C >= x | x, z_row)
  tail_prob <- function(x, z_row) {
    if (!is.null(pr_fun)) {
      pr_fun(x, z_row)
    } else {
      ff <- function(c) dc_cxz(c, x, z_row)
      integrate(ff, lower = x, upper = upper)$value
    }
  }

  pr_vec <- rep(NA_real_, n)
  idx1 <- which(delta == 1L)
  if (length(idx1) > 0) {
    pr_vec[idx1] <- vapply(idx1, function(i) tail_prob(w[i], z[i, , drop = TRUE]), numeric(1))
    if (any(!is.finite(pr_vec[idx1]) | pr_vec[idx1] <= 0)) {
      stop("Non-finite or non-positive tail probability encountered. Check your C|X,Z specification or bounds.")
    }
  }

  # ---- per-observation score
  psi_i <- function(beta, i) {
    if (delta[i] == 0) {
      rep(0, K)
    } else {
      S_beta_chk(beta, y[i], w[i], z[i, , drop = TRUE]) / pr_vec[i]
    }
  }

  # ---- estimating equations and solve
  ee <- function(beta) {
    rowSums(sapply(seq_len(n), function(i) psi_i(beta, i)))
  }

  fit <- nleqslv::nleqslv(x = beta_init, fn = ee, method = "Broyden",
                          control = list(maxit = 1000))
  beta_hat <- as.numeric(fit$x)

  # ---- psi matrix and J_hat at beta_hat
  PSI   <- sapply(seq_len(n), function(i) psi_i(beta_hat, i))  # p x n
  V_hat <- (PSI %*% t(PSI)) / n

  J_sum <- Reduce(`+`, lapply(seq_len(n), function(i) {
    numDeriv::jacobian(function(b) psi_i(b, i), beta_hat)
  }))
  J_hat <- J_sum / n

  J_inv  <- solve(J_hat)
  covbt  <- (J_inv %*% V_hat %*% t(J_inv)) / n
  sebt   <- sqrt(diag(covbt))

  # ---- names
  if (p == (2 + k)) {
    nm <- c("(Intercept)", "x",
            if (!is.null(colnames(z))) colnames(z) else paste0("z", seq_len(k)))
  } else {
    nm <- paste0("beta", seq_len(p))
  }
  names(beta_hat) <- nm
  rownames(covbt) <- colnames(covbt) <- nm
  names(sebt) <- nm
  rownames(PSI) <- nm
  colnames(PSI) <- paste0("i", seq_len(n))
  rownames(J_hat) <- colnames(J_hat) <- nm

  list(
    coef = beta_hat,
    cov  = covbt,
    se   = sebt,
    PSI  = PSI,
    J_hat = J_hat
  )
}
