#' Apply Complete Case estimator to right-censored covariate data; return coef, cov, se
#' (beta dimension is inferred from S_beta_fun output length)
#'
#' @param y Numeric vector of responses (length n).
#' @param w Numeric vector W = min(C, X) (length n).
#' @param delta 0/1 vector (length n): 1 if X <= C, 0 otherwise.
#' @param z Numeric vector (n) or matrix (n x k) of covariates Z.
#' @param beta_init Numeric initial value for beta (length p, will be validated against S_beta_fun).
#' @param S_beta_fun Function: S_beta_fun(beta, y_i, x_i, z_row) -> numeric vector of length p.
#'
#' @return list with:
#'   - coef : \eqn{\hat\beta} (length p)
#'   - cov  : estimated covariance (p x p)
#'   - se   : standard errors sqrt(diag(cov))
#'   - PSI  : p x n matrix of per-observation scores at \eqn{\hat\beta}
#'   - J_hat: p x p average Jacobian (bread) at \eqn{\hat\beta}
#' @export
cc <- function(y, w, delta, z, beta_init, S_beta_fun) {
  if (!requireNamespace("numDeriv", quietly = TRUE)) {
    stop("Package 'numDeriv' is required for cc(). Please install it.")
  }
  if (!requireNamespace("nleqslv", quietly = TRUE)) {
    stop("Package 'nleqslv' is required for cc(). Please install it.")
  }
  if (!is.function(S_beta_fun)) {
    stop("S_beta_fun must be a function(beta, y_i, x_i, z_row).")
  }

  ## ---- basic checks & shape Z
  n <- length(y)
  stopifnot(length(w) == n, length(delta) == n)

  if (is.null(dim(z))) {
    Z <- matrix(as.numeric(z), nrow = n, ncol = 1)
    colnames(Z) <- if (!is.null(names(z))) names(z) else "z1"
  } else {
    Z <- as.matrix(z)
    stopifnot(nrow(Z) == n)
  }
  k <- ncol(Z)

  if (any(!delta %in% c(0, 1))) stop("delta must be 0/1.")

  ## ---- infer p (beta dimension) from S_beta_fun
  i_probe <- which(delta == 1L)[1]
  if (is.na(i_probe)) i_probe <- 1L  # if all censored, still probe with w as x
  z_row_probe <- Z[i_probe, , drop = TRUE]
  s_probe <- S_beta_fun(beta_init, y[i_probe], w[i_probe], z_row_probe)
  if (!is.numeric(s_probe)) stop("S_beta_fun must return a numeric vector.")
  p <- length(s_probe)

  if (length(beta_init) != p) {
    stop(sprintf("beta_init length (%d) must match S_beta_fun output length p = %d.", length(beta_init), p))
  }

  ## ---- to validate score length everywhere
  S_beta_chk <- function(beta, y_i, x_i, z_row) {
    s <- S_beta_fun(beta, y_i, x_i, z_row)
    if (!is.numeric(s)) stop("S_beta_fun must return a numeric vector.")
    if (length(s) != p) {
      stop(sprintf("S_beta_fun must return length %d consistently; got %d.", p, length(s)))
    }
    s
  }

  ## ---- estimating equations: sum_i Delta_i S_beta = 0  (length p)
  ee <- function(beta, y, w, delta, Z) {
    PSI <- sapply(seq_len(n), function(i) {
      if (delta[i] == 0) {
        rep(0, p)
      } else {
        S_beta_chk(beta, y[i], w[i], Z[i, , drop = TRUE])
      }
    })
    rowSums(PSI)
  }

  ## ---- solve for beta_hat
  fit <- nleqslv::nleqslv(beta_init, ee, y = y, w = w, delta = delta, Z = Z)
  beta_hat <- as.numeric(fit$x)

  ## ---- psi matrix at beta_hat (p x n), obtain V_hat
  PSI <- sapply(seq_len(n), function(i) {
    if (delta[i] == 0) {
      rep(0, p)
    } else {
      S_beta_chk(beta_hat, y[i], w[i], Z[i, , drop = TRUE])
    }
  })
  V_hat <- (PSI %*% t(PSI)) / n

  ## ---- obtain J_hat
  psi_i <- function(b, i) {
    if (delta[i] == 0) {
      rep(0, p)
    } else {
      S_beta_chk(b, y[i], w[i], Z[i, , drop = TRUE])
    }
  }
  J_sum <- Reduce(`+`, lapply(seq_len(n), function(i) {
    numDeriv::jacobian(function(b) psi_i(b, i), beta_hat)
  }))
  J_hat <- J_sum / n

  ## ---- estimated covariance: (1/n) J^{-1} V J^{-T}
  Jinv   <- solve(J_hat)
  cov_bt <- (Jinv %*% V_hat %*% t(Jinv)) / n
  se_bt  <- sqrt(diag(cov_bt))

  ## ---- names of results
  if (p == (2 + k)) {
    nm <- c("(Intercept)", "x",
            if (!is.null(colnames(Z))) colnames(Z) else paste0("z", seq_len(k)))
  } else {
    nm <- paste0("beta", seq_len(p))
  }
  names(beta_hat) <- nm
  rownames(cov_bt) <- colnames(cov_bt) <- nm
  names(se_bt) <- nm
  rownames(PSI) <- nm
  colnames(PSI) <- paste0("i", seq_len(n))
  rownames(J_hat) <- colnames(J_hat) <- nm

  list(
    coef  = beta_hat,
    cov   = cov_bt,
    se    = se_bt,
    PSI   = PSI,
    J_hat = J_hat
  )
}
