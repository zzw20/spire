#' Apply MLE to right-censored covariate data; return coef, cov, se
#' (beta dimension is inferred from S_beta_fun output length)
#'
#' @param y Numeric vector of responses (length n).
#' @param w Numeric vector W = min(C, X) (length n).
#' @param delta 0/1 vector (length n): 1 if X <= C, 0 otherwise.
#' @param z Numeric vector (n) or matrix (n x k) of covariates Z.
#' @param beta_init Numeric initial value for beta (length p, will be validated against S_beta_fun).
#' @param S_beta_fun Function: S_beta_fun(beta, y_i, x_i, z_row) -> numeric vector of length p.
#' @param f_x_cz Function (x, c, z_row) -> density f_{X|C,Z}(x | c, z_row). Ignored when method = "KM".
#' @param f_y_xz Function (beta, y_i, x, z_row) -> density f_{Y|X,Z}(y_i | x, z_row).
#' @param method "continuous", "discrete", or "KM" (default "continuous").
#' @param m Integer, number of X grid points (only used for "discrete"). Default 30.
#' @param x_grid_range numeric(2): c(x_min, x_max) for the grid (only for "discrete").
#'        If NULL, uses mean(w) ± 3*sd(w).
#' @param upper Numeric, upper limit for x-integrals when method="continuous" (default Inf).
#' @param h Positive bandwidth for the Gaussian kernel in method="KM". Required if method="KM".
#' @param l Integer grid length for z1 interpolation in method="KM" (default 20).
#'
#' @return list(coef, cov, se, PSI, J_hat)
#' @export
mle <- function(y, w, delta, z, beta_init,
                f_x_cz = NULL,
                f_y_xz,
                S_beta_fun,
                method = c("continuous", "discrete", "KM"),
                m = 30,
                x_grid_range = NULL,
                upper = Inf,
                h = NULL,
                l = 20) {

  method <- match.arg(method)

  if (!requireNamespace("nleqslv", quietly = TRUE))
    stop("Please install 'nleqslv'.")
  if (!requireNamespace("numDeriv", quietly = TRUE))
    stop("Please install 'numDeriv'.")

  stopifnot(is.function(S_beta_fun), is.function(f_y_xz))
  if (method != "KM" && !is.function(f_x_cz))
    stop("f_x_cz must be supplied for method = 'continuous' or 'discrete' (ignored for 'KM').")
  if (any(!delta %in% c(0, 1))) stop("delta must be 0/1.")

  n <- length(y)
  stopifnot(length(w) == n, length(delta) == n)

  # Z -> n x k (for KM we need at least 2 columns: z1,z2)
  if (is.null(dim(z))) {
    Z <- matrix(as.numeric(z), nrow = n, ncol = 1)
  } else {
    Z <- as.matrix(z); stopifnot(nrow(Z) == n)
  }
  k <- ncol(Z)

  # ---- Probe S_beta_fun once to infer p and validate beta_init length
  i_probe <- which(delta == 1L)[1]
  if (is.na(i_probe)) i_probe <- 1L
  z_probe <- as.numeric(Z[i_probe, , drop = FALSE])
  s_probe <- S_beta_fun(beta_init, y[i_probe], w[i_probe], z_probe)
  if (!is.numeric(s_probe) || length(s_probe) < 1L)
    stop("S_beta_fun must return a non-empty numeric vector.")
  p <- length(s_probe)
  if (length(beta_init) != p)
    stop(sprintf("beta_init must have length %d to match S_beta_fun.", p))

  # ---------------- KM branch: drop-in of your code ----------------
  if (method == "KM") {
    if (is.null(h) || !is.numeric(h) || h <= 0)
      stop("For method='KM', provide a positive bandwidth h.")
    if (k < 2)
      stop("KM method assumes z has at least two columns: z1 (continuous), z2 (discrete).")

    # Order by w
    index.o <- order(w)
    y.o     <- y[index.o]
    w.o     <- w[index.o]
    delta.o <- delta[index.o]
    w.o1    <- w.o[delta.o == 1]      # event times
    Z.o     <- Z[index.o, , drop = FALSE]
    z1.o    <- Z.o[, 1]
    z2.o    <- Z.o[, 2]

    # grids for X and Z
    x.a  <- w.o1
    z1.a <- seq(from = 0, to = 1, length.out = l)
    z2.a <- unique(Z[, 2])

    # define kernel function
    kern <- function(cond, cond_data, h) {
      exp(- 0.5 * apply(as.matrix(cond_data), 1,
                        function(x) sum((cond - x)^2)) / h^2) / (sqrt(2*pi)*h)
    }

    # KM survival (weighted by z1 kernel, stratified by z2)
    surv_x2_km <- function(t, w_data, delta_data, z1, z2, z1_data, z2_data, h1) {
      n_ <- length(w_data)
      idx_j <- which((w_data[z2_data == z2] <= t) & (delta_data[z2_data == z2] == 1))
      if (length(idx_j) != 0) {
        kernel_vals <- kern(z1, z1_data[z2_data == z2], h1)
        denom <- sapply((w_data[z2_data == z2])[idx_j], function(wj) {
          sum(kernel_vals * (w_data[z2_data == z2] >= wj))
        })
        log_vals <- log(pmax(1 - kernel_vals[idx_j] / denom, 1/n_))
        exp(sum(log_vals))
      } else 1
    }

    # f.xz.hat evaluated on x.a = w.o1
    f_xz_hat_km <- function(z1.i, z2.i) {
      temp.surv <- sapply(w.o1, function(t) surv_x2_km(t, w, delta, z1.i, z2.i, Z[,1], Z[,2], h))
      temp.dist <- 1 - temp.surv
      temp.dist - c(0, temp.dist[1:length(temp.dist) - 1])
    }

    f.xz.temp2 <- NULL
    for (i in seq_along(z1.a)) {
      for (j in seq_along(z2.a)) {
        f.xz.temp2 <- cbind(f.xz.temp2, f_xz_hat_km(z1.a[i], z2.a[j]))
      }
    }
    f.xz.array <- array(f.xz.temp2, dim = c(length(w.o1), length(z2.a), l))

    # estimating function
    impe_func_km <- function(beta, y_i, w_i, delta_i, z1_i, z2_i) {
      z_row <- c(z1_i, z2_i, if (k > 2) rep(NA_real_, k - 2) else NULL)
      z_row <- as.numeric(z_row[seq_len(k)])
      if (delta_i == 0) {
        iL <- findInterval(z1_i, z1.a, all.inside = TRUE)
        if (iL >= l) iL <- l - 1L
        j <- match(z2_i, z2.a)
        if (is.na(j)) return(rep(0, p))

        p_vec <- f.xz.array[, j, iL] +
          (z1_i - z1.a[iL]) * (f.xz.array[, j, iL + 1] - f.xz.array[, j, iL]) /
          (z1.a[iL + 1] - z1.a[iL])

        mask <- as.numeric(x.a > w_i)
        fy   <- f_y_xz(beta, y_i, x.a, z_row)
        denom <- sum(fy * mask * p_vec)
        if (!is.finite(denom) || denom <= 0) return(rep(0, p))

        s_mat <- t(sapply(x.a, function(xj) S_beta_fun(beta, y_i, xj, z_row))) # m x p
        as.numeric(colSums(s_mat * (fy * mask * p_vec)) / denom)
      } else {
        S_beta_fun(beta, y_i, w_i, z_row)
      }
    }

    # solve
    ee <- function(beta) {
      res <- mapply(impe_func_km,
                    y_i = y, w_i = w, delta_i = delta,
                    z1_i = Z[,1], z2_i = Z[,2],
                    MoreArgs = list(beta = beta), SIMPLIFY = FALSE)
      rowSums(do.call(cbind, res))
    }
    sol <- nleqslv::nleqslv(beta_init, ee)
    beta_hat <- as.numeric(sol$x)

    # PSI & J_hat at beta_hat
    psi_i <- function(b, i)
      impe_func_km(b, y[i], w[i], delta[i], Z[i,1], Z[i,2])

    PSI <- sapply(seq_len(n), function(i) psi_i(beta_hat, i))
    V_hat <- (PSI %*% t(PSI)) / n

    J_sum <- Reduce(`+`, lapply(seq_len(n), function(i) {
      numDeriv::jacobian(function(b) psi_i(b, i), beta_hat)
    }))
    J_hat <- J_sum / n

    J_inv  <- solve(J_hat)
    cov_bt <- (J_inv %*% V_hat %*% t(J_inv)) / n
    se_bt  <- sqrt(diag(cov_bt))

    nm <- if (p == (2 + k)) {
      c("(Intercept)", "x",
        if (!is.null(colnames(Z))) colnames(Z) else paste0("z", seq_len(k)))
    } else paste0("beta", seq_len(p))
    names(beta_hat) <- nm
    rownames(cov_bt) <- colnames(cov_bt) <- nm
    names(se_bt) <- nm
    rownames(PSI) <- nm
    colnames(PSI) <- paste0("i", seq_len(n))
    rownames(J_hat) <- colnames(J_hat) <- nm

    return(list(coef = beta_hat, cov = cov_bt, se = se_bt, PSI = PSI, J_hat = J_hat))
  }

  # ------------- Non-KM branches ------------------

  # Vectorized helpers for integrate()/grid in x
  S_comp_k    <- function(beta, y_i, x, z_row, j) S_beta_fun(beta, y_i, x, z_row)[j]
  S_comp_k_v  <- function(beta, y_i, z_row, j) Vectorize(function(x) S_comp_k(beta, y_i, x, z_row, j), "x")
  f_y_xz_v    <- function(beta, y_i, z_row)  Vectorize(function(x) f_y_xz(beta, y_i, x, z_row), "x")
  f_x_cz_vfn  <- function(c_i, z_row)        Vectorize(function(x) f_x_cz(x, c_i, z_row), "x")

  # X grid for "discrete" method
  if (method == "discrete") {
    if (is.null(x_grid_range)) {
      rng <- mean(w, na.rm = TRUE) + c(-3, 3) * stats::sd(w, na.rm = TRUE)
    } else {
      stopifnot(is.numeric(x_grid_range), length(x_grid_range) == 2,
                x_grid_range[1] < x_grid_range[2])
      rng <- x_grid_range
    }
    x_grid <- seq(rng[1], rng[2], length.out = m)
  }

  psi_i_cont <- function(beta, i) {
    z_row <- as.numeric(Z[i, , drop = FALSE])
    if (delta[i] == 1) return(S_beta_fun(beta, y[i], w[i], z_row))
    fy   <- f_y_xz_v(beta, y[i], z_row)
    fxc  <- f_x_cz_vfn(w[i], z_row)
    den <- integrate(function(x) fy(x) * fxc(x), lower = w[i], upper = upper)$value
    if (!is.finite(den) || den <= 0) return(rep(0, p))
    out <- numeric(p)
    for (j in seq_len(p)) {
      num_j <- integrate(function(x)
        S_comp_k_v(beta, y[i], z_row, j)(x) * fy(x) * fxc(x),
        lower = w[i], upper = upper)$value
      out[j] <- num_j / den
    }
    out
  }

  psi_i_disc <- function(beta, i) {
    z_row <- as.numeric(Z[i, , drop = FALSE])
    if (delta[i] == 1) return(S_beta_fun(beta, y[i], w[i], z_row))
    p_vec <- f_x_cz(x_grid, w[i], z_row)
    p_wts <- p_vec / sum(p_vec)
    mask  <- as.numeric(x_grid > w[i])
    fy    <- f_y_xz(beta, y[i], x_grid, z_row)
    pr_c <- sum(fy * mask * p_wts)
    if (!is.finite(pr_c) || pr_c <= 0) return(rep(0, p))
    out <- numeric(p)
    for (j in seq_len(p)) {
      s_j   <- sapply(x_grid, function(xj) S_beta_fun(beta, y[i], xj, z_row)[j])
      num_j <- sum(s_j * fy * mask * p_wts)
      out[j] <- num_j / pr_c
    }
    out
  }

  psi_i <- switch(method,
                  continuous = psi_i_cont,
                  discrete   = psi_i_disc)

  ee <- function(beta) {
    res <- sapply(seq_len(n), function(i) psi_i(beta, i))
    rowSums(res)
  }
  sol <- nleqslv::nleqslv(beta_init, ee)
  beta_hat <- as.numeric(sol$x)

  # PSI & J_hat at beta_hat
  PSI   <- sapply(seq_len(n), function(i) psi_i(beta_hat, i))
  V_hat <- (PSI %*% t(PSI)) / n

  J_sum <- Reduce(`+`, lapply(seq_len(n), function(i) {
    numDeriv::jacobian(function(b) psi_i(b, i), beta_hat)
  }))
  J_hat <- J_sum / n

  J_inv  <- solve(J_hat)
  cov_bt <- (J_inv %*% V_hat %*% t(J_inv)) / n
  se_bt  <- sqrt(diag(cov_bt))

  # Names
  nm <- if (p == (2 + k)) {
    c("(Intercept)", "x",
      if (!is.null(colnames(Z))) colnames(Z) else paste0("z", seq_len(k)))
  } else paste0("beta", seq_len(p))
  names(beta_hat) <- nm
  rownames(cov_bt) <- colnames(cov_bt) <- nm
  names(se_bt) <- nm
  rownames(PSI) <- nm
  colnames(PSI) <- paste0("i", seq_len(n))
  rownames(J_hat) <- colnames(J_hat) <- nm

  list(coef = beta_hat, cov = cov_bt, se = se_bt, PSI = PSI, J_hat = J_hat)
}
