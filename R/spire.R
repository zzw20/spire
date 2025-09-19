#' Apply SPIRE to right-censored covariate data; return coef, cov, se
#' Supports three modes:
#'   - method="continuous": parametric integrals over x using f_{X|C,Z} (needs f_x_cz, upper)
#'   - method="discrete"  : parametric grid-sums over a fixed x grid using f_{X|C,Z}
#'   - method="KM"        : nonparametric f_{X|Z} via KM on event times, then smoothed onto x_grid
#'
#' Beta dimension p is inferred from S_beta_fun(beta, y_i, x_i, z_row).
#'
#' @param y Numeric vector of responses (length n).
#' @param w Numeric vector W = min(C, X) (length n).
#' @param delta 0/1 vector (length n): 1 if X <= C, 0 otherwise.
#' @param z Numeric vector (n) or matrix (n x k) of covariates Z.
#' @param beta_init Numeric initial value for beta (length p, will be validated against S_beta_fun).
#' @param S_beta_fun Function: S_beta_fun(beta, y_i, x_i, z_row) -> numeric vector of length p.
#' @param m Integer, number of X grid points (default 30).
#' @param l Integer, number of Z1 grid points for KM tabulation (default 20).
#' @param x_grid_range numeric(2) range for x_grid; if NULL uses range(w[delta==1]) else range(w).
#' @param f_x_cz function(x, c, z_row) -> density f_{X|C,Z}(x | c, z_row). Required unless method="KM".
#' @param f_y_xz function(beta, y, x, z_row) -> density f_{Y|X,Z}(y | x, z_row). Need not vectorize in x.
#' @param method One of c("continuous","discrete","KM"). Default "continuous".
#' @param upper Numeric, upper limit for x-integrals when method="continuous" (default Inf).
#' @param h_z1 Bandwidth for KM weighting over Z1 (required when method="KM").
#' @param h_x  Bandwidth for smoothing event-time masses to x_grid (required when method="KM").
#'
#' @return list(coef, cov, se, PSI, J_hat)
#' @export
spire <- function(y, w, delta, z,
                  beta_init,
                  m = 30,
                  l = 20,
                  x_grid_range = NULL,
                  f_x_cz = NULL,
                  f_y_xz,
                  S_beta_fun,
                  method = c("continuous", "discrete", "KM"),
                  upper = Inf,
                  h_z1 = NULL,
                  h_x  = NULL) {

  method <- match.arg(method)

  if (!requireNamespace("nleqslv", quietly = TRUE)) stop("Install 'nleqslv'.")
  if (!requireNamespace("pracma",  quietly = TRUE)) stop("Install 'pracma'.")
  if (!requireNamespace("MASS",    quietly = TRUE)) stop("Install 'MASS'.")

  if (!is.function(S_beta_fun)) stop("S_beta_fun must be function(beta, y, x, z_row).")
  if (!is.function(f_y_xz))     stop("f_y_xz must be function(beta, y, x, z_row).")
  if (method != "KM" && !is.function(f_x_cz))
    stop("f_x_cz must be supplied unless method='KM'.")
  if (method == "KM") {
    if (is.null(h_z1) || !is.numeric(h_z1) || h_z1 <= 0)
      stop("For method='KM', provide positive bandwidth h_z1.")
    if (is.null(h_x)  || !is.numeric(h_x)  || h_x  <= 0)
      stop("For method='KM', provide positive bandwidth h_x.")
  }

  n <- length(y)
  stopifnot(length(w) == n, length(delta) == n)

  # Coerce Z -> n x k
  if (is.null(dim(z))) {
    Z <- matrix(as.numeric(z), nrow = n, ncol = 1)
    colnames(Z) <- if (!is.null(names(z))) names(z) else "z1"
  } else {
    Z <- as.matrix(z); stopifnot(nrow(Z) == n)
    if (is.null(colnames(Z)))
      colnames(Z) <- paste0("z", seq_len(ncol(Z)))
  }
  k <- ncol(Z)
  if (any(!delta %in% c(0, 1))) stop("delta must be 0/1.")

  # Infer p (beta dimension)
  i_probe <- which(delta == 1L)[1]; if (is.na(i_probe)) i_probe <- 1L
  z_probe <- as.numeric(Z[i_probe, , drop = FALSE])
  s_probe <- S_beta_fun(beta_init, y[i_probe], w[i_probe], z_probe)
  if (!is.numeric(s_probe) || length(s_probe) < 1L)
    stop("S_beta_fun must return a non-empty numeric vector.")
  p <- length(s_probe)
  if (length(beta_init) != p)
    stop(sprintf("beta_init must have length %d to match S_beta_fun.", p))

  # x grid
  if (!is.null(x_grid_range)) {
    stopifnot(is.numeric(x_grid_range), length(x_grid_range) == 2, x_grid_range[1] < x_grid_range[2])
    x_grid <- seq(x_grid_range[1], x_grid_range[2], length.out = m)
  } else {
    ev <- w[delta == 1]
    xr <- if (length(ev) >= 2) range(ev, finite = TRUE) else range(w, finite = TRUE)
    x_grid <- seq(xr[1], xr[2], length.out = m)
  }

  # GH nodes/weights
  gh <- pracma::gaussHermite(10)
  gh_nodes   <- gh$x
  gh_weights <- gh$w

  z_row_at <- function(i) as.numeric(Z[i, , drop = FALSE])

  # Helpers
  S_comp_j   <- function(beta, y_i, x, z_row, j) S_beta_fun(beta, y_i, x, z_row)[j]
  S_comp_j_v <- function(beta, y_i, z_row, j) Vectorize(function(x) S_comp_j(beta, y_i, x, z_row, j), "x")
  f_y_xz_v   <- function(beta, y_i, z_row)  Vectorize(function(x) f_y_xz(beta, y_i, x, z_row), "x")

  mu_for_GH <- function(beta, x, z_row) {
    if (p == (2 + k)) {
      beta[1] + beta[2]*x + sum(beta[-(1:2)] * z_row)
    } else {
      mu_main <- beta[1] + beta[2]*x + sum(beta[3:(2+k)] * z_row)
      mu_int  <- beta[p-1] * x * z_row[k]
      mu_main + mu_int
    }
  }
  sd_for_GH <- function(beta) if (p == (2 + k)) 1 else sqrt(beta[p])

  ##### ----- parametric branches -----
  if (method %in% c("continuous", "discrete")) {

    S_beta_obs_cont <- function(beta, y_i, w_i, delta_i, z_row) {
      if (delta_i == 1) return(S_beta_fun(beta, y_i, w_i, z_row))
      den <- stats::integrate(function(x) f_y_xz_v(beta, y_i, z_row)(x) * f_x_cz(x, w_i, z_row),
                              lower = w_i, upper = upper)$value
      if (!is.finite(den) || den <= 0) return(rep(0, p))
      vapply(seq_len(p), function(j) {
        num_j <- stats::integrate(function(x)
          S_comp_j_v(beta, y_i, z_row, j)(x) *
            f_y_xz_v(beta, y_i, z_row)(x) *
            f_x_cz(x, w_i, z_row),
          lower = w_i, upper = upper)$value
        num_j / den
      }, numeric(1))
    }

    S_beta_obs_disc <- function(beta, y_i, w_i, delta_i, z_row) {
      if (delta_i == 1) return(S_beta_fun(beta, y_i, w_i, z_row))
      p_vec <- f_x_cz(x_grid, w_i, z_row); p_wts <- p_vec / sum(p_vec)
      mask  <- as.numeric(x_grid > w_i)
      fy    <- f_y_xz(beta, y_i, x_grid, z_row)
      denom <- sum(fy * mask * p_wts)
      if (!is.finite(denom) || den <= 0) return(rep(0, p))
      vapply(seq_len(p), function(j) {
        s_j <- sapply(x_grid, function(xq) S_beta_fun(beta, y_i, xq, z_row)[j])
        sum(s_j * fy * mask * p_wts) / denom
      }, numeric(1))
    }

    S_beta_obs <- if (method == "continuous") S_beta_obs_cont else S_beta_obs_disc

    b_cz <- function(beta, c_i, x_grid, z_row) {
      p_vec <- f_x_cz(x_grid, c_i, z_row); p_wts <- p_vec / sum(p_vec)
      temp2v <- function(y_val) {
        fy   <- f_y_xz(beta, y_val, x_grid, z_row)
        mask <- as.numeric(c_i < x_grid)
        den  <- sum(mask * fy * p_wts)
        if (!is.finite(den) || den <= 0) return(rep(0, p))
        vapply(seq_len(p), function(j) {
          s_j <- vapply(x_grid, function(xq) S_comp_j(beta, y_val, xq, z_row, j), numeric(1))
          sum(mask * s_j * fy * p_wts) / den
        }, numeric(1))
      }
      res <- sapply(x_grid, function(xq) {
        mu_y <- mu_for_GH(beta, xq, z_row); sd_y <- sd_for_GH(beta)
        rowSums(sapply(seq_along(gh_nodes), function(idx) {
          y_val <- mu_y + sqrt(2) * sd_y * gh_nodes[idx]
          (gh_weights[idx] / sqrt(pi)) * temp2v(y_val)
        }, simplify = "matrix"))
      }, simplify = "matrix")
      if (!is.matrix(res) || !identical(dim(res), c(p, length(x_grid))))
        res <- matrix(res, nrow = p, ncol = length(x_grid))
      res
    }

    A_cz <- function(beta, c_i, x_grid, z_row) {
      p_vec <- f_x_cz(x_grid, c_i, z_row); p_wts <- p_vec / sum(p_vec)
      temp4 <- function(y_val) {
        wts <- as.numeric(c_i < x_grid) * f_y_xz(beta, y_val, x_grid, z_row) * p_wts
        sw  <- sum(wts); if (!is.finite(sw) || sw <= 0) return(rep(0, length(x_grid)))
        wts / sw
      }
      mat_res <- sapply(x_grid, function(xq) {
        mu_y <- mu_for_GH(beta, xq, z_row); sd_y <- sd_for_GH(beta)
        rowSums(sapply(seq_along(gh_nodes), function(idx) {
          y_val <- mu_y + sqrt(2) * sd_y * gh_nodes[idx]
          (gh_weights[idx] / sqrt(pi)) * temp4(y_val)
        }, simplify = "matrix"))
      }, simplify = "matrix")
      t(mat_res)
    }

    a0_mat <- function(beta, w_i, delta_i, x_grid, z_row) {
      if (delta_i == 0) {
        A <- A_cz(beta, w_i, x_grid, z_row)
        B <- b_cz(beta, w_i, x_grid, z_row)
        t(MASS::ginv(A) %*% t(B))
      } else {
        matrix(0, nrow = p, ncol = length(x_grid))
      }
    }

    S_eff <- function(beta, y_i, w_i, delta_i, z_row, x_grid) {
      if (delta_i == 0) {
        p_vec  <- f_x_cz(x_grid, w_i, z_row); p_wts <- p_vec / sum(p_vec)
        Sb     <- S_beta_obs(beta, y_i, w_i, delta_i, z_row)
        A0     <- a0_mat(beta, w_i, delta_i, x_grid, z_row)
        numer  <- as.numeric(w_i < x_grid) * p_wts * f_y_xz(beta, y_i, x_grid, z_row)
        sNumer <- sum(numer)
        if (!is.finite(sNumer) || sNumer <= 0) return(Sb)
        drop(Sb - A0 %*% matrix(numer / sNumer, ncol = 1))
      } else {
        S_beta_obs(beta, y_i, w_i, delta_i, z_row)
      }
    }

    ee <- function(beta) {
      rowSums(sapply(seq_len(n), function(i) {
        S_eff(beta, y[i], w[i], delta[i], z_row_at(i), x_grid)
      }))
    }

  } else {
    ##### ----- KM branch -----

    if (k < 2)
      stop("KM method assumes z has at least two columns: z1 (continuous), z2 (discrete).")

    z2_levels <- unique(Z[, 2])
    w_ev <- sort(w[delta == 1])

    kern_z1 <- function(cond, cond_data, h) {
      exp(-0.5 * ((cond - cond_data)^2) / h^2) / (sqrt(2*pi) * h)
    }
    kern_x <- function(x0, x_support, h, weight_vec) {
      sum(exp(-0.5 * ((x0 - x_support)^2) / h^2) / (sqrt(2*pi) * h) * weight_vec)
    }

    surv_x2 <- function(t, w_data, delta_data, z1, z2, z1_data, z2_data, h1) {
      idx <- which(z2_data == z2)
      if (!length(idx)) return(1)
      w_s  <- w_data[idx]; d_s <- delta_data[idx]; z1_s <- z1_data[idx]
      j    <- which((w_s <= t) & (d_s == 1))
      if (!length(j)) return(1)
      kw   <- kern_z1(z1, z1_s, h1)
      denom <- sapply(w_s[j], function(wj) sum(kw * (w_s >= wj)))
      log_vals <- log(pmax(1 - (kw[j] / denom), 1/length(w_s)))
      exp(sum(log_vals))
    }

    z1_grid <- seq(0, 1, length.out = l)

    f_xz_event_list <- vector("list", length(z1_grid) * length(z2_levels))
    cc <- 1L
    for (z1g in z1_grid) {
      for (z2g in z2_levels) {
        S_vals <- sapply(w_ev, function(t)
          surv_x2(t, w, delta, z1g, z2g, Z[,1], Z[,2], h_z1))
        F_vals <- 1 - S_vals
        pmf_ev <- F_vals - c(0, F_vals[-length(F_vals)])
        f_xz_event_list[[cc]] <- pmf_ev
        cc <- cc + 1L
      }
    }
    f_xz_event_array <- array(
      data = do.call(cbind, f_xz_event_list),
      dim  = c(length(w_ev), length(z2_levels), length(z1_grid))
    )

    find_LR <- function(z1i) {
      iL <- base::findInterval(z1i, z1_grid, rightmost.closed = TRUE, all.inside = TRUE)
      iL <- max(1, min(iL, length(z1_grid) - 1))
      c(iL = iL, iR = iL + 1)
    }

    build_p_vec <- function(z_row) {
      z1i <- z_row[1]; z2i <- z_row[2]
      jz2 <- match(z2i, z2_levels)
      LR  <- find_LR(z1i); iL <- LR["iL"]; iR <- LR["iR"]
      pL <- sapply(x_grid, function(x) kern_x(x, w_ev, h_x, f_xz_event_array[, jz2, iL]))
      pR <- sapply(x_grid, function(x) kern_x(x, w_ev, h_x, f_xz_event_array[, jz2, iR]))
      pL + (z1i - z1_grid[iL]) * (pR - pL) / (z1_grid[iR] - z1_grid[iL])
    }

    S_beta_obs_km <- function(beta, y_i, w_i, delta_i, z_row) {
      if (delta_i == 1) return(S_beta_fun(beta, y_i, w_i, z_row))
      p_vec <- build_p_vec(z_row)
      mask  <- as.numeric(x_grid > w_i)
      fy    <- f_y_xz(beta, y_i, x_grid, z_row)
      denom <- sum(mask * p_vec * fy)
      if (!is.finite(denom) || denom <= 0) return(rep(0, p))
      vapply(seq_len(p), function(j) {
        s_j <- sapply(x_grid, function(xq) S_beta_fun(beta, y_i, xq, z_row)[j])
        sum(s_j * mask * p_vec * fy) / denom
      }, numeric(1))
    }

    b_cz_km <- function(beta, c_i, x_grid, z_row, p_vec) {
      temp2v <- function(y_val) {
        fy   <- f_y_xz(beta, y_val, x_grid, z_row)
        mask <- as.numeric(c_i < x_grid)
        den  <- sum(mask * fy * p_vec)
        if (!is.finite(den) || den <= 0) return(rep(0, p))
        vapply(seq_len(p), function(j) {
          s_j <- vapply(x_grid, function(xq) S_comp_j(beta, y_val, xq, z_row, j), numeric(1))
          sum(mask * s_j * fy * p_vec) / den
        }, numeric(1))
      }
      res <- sapply(x_grid, function(xq) {
        mu_y <- mu_for_GH(beta, xq, z_row); sd_y <- sd_for_GH(beta)
        rowSums(sapply(seq_along(gh_nodes), function(idx) {
          y_val <- mu_y + sqrt(2) * sd_y * gh_nodes[idx]
          (gh_weights[idx] / sqrt(pi)) * temp2v(y_val)
        }, simplify = "matrix"))
      }, simplify = "matrix")
      if (!is.matrix(res) || !identical(dim(res), c(p, length(x_grid))))
        res <- matrix(res, nrow = p, ncol = length(x_grid))
      res
    }

    A_cz_km <- function(beta, c_i, x_grid, z_row, p_vec) {
      temp4 <- function(y_val) {
        wts <- as.numeric(c_i < x_grid) * f_y_xz(beta, y_val, x_grid, z_row) * p_vec
        sw  <- sum(wts); if (!is.finite(sw) || sw <= 0) return(rep(0, length(x_grid)))
        wts / sw
      }
      mat_res <- sapply(x_grid, function(xq) {
        mu_y <- mu_for_GH(beta, xq, z_row); sd_y <- sd_for_GH(beta)
        rowSums(sapply(seq_along(gh_nodes), function(idx) {
          y_val <- mu_y + sqrt(2) * sd_y * gh_nodes[idx]
          (gh_weights[idx] / sqrt(pi)) * temp4(y_val)
        }, simplify = "matrix"))
      }, simplify = "matrix")
      t(mat_res)
    }

    a0_mat_km <- function(beta, w_i, delta_i, x_grid, z_row, p_vec) {
      if (delta_i == 1) return(matrix(0, nrow = p, ncol = length(x_grid)))
      A <- A_cz_km(beta, w_i, x_grid, z_row, p_vec)
      B <- b_cz_km(beta, w_i, x_grid, z_row, p_vec)
      t(MASS::ginv(A) %*% t(B))
    }

    S_eff <- function(beta, y_i, w_i, delta_i, z_row, x_grid) {
      if (delta_i == 1) return(S_beta_fun(beta, y_i, w_i, z_row))
      p_vec <- build_p_vec(z_row)
      Sb    <- S_beta_obs_km(beta, y_i, w_i, delta_i, z_row)
      A0    <- a0_mat_km(beta, w_i, delta_i, x_grid, z_row, p_vec)
      numer <- as.numeric(w_i < x_grid) * p_vec * f_y_xz(beta, y_i, x_grid, z_row)
      sN    <- sum(numer)
      if (!is.finite(sN) || sN <= 0) return(Sb)
      drop(Sb - A0 %*% matrix(numer / sN, ncol = 1))
    }

    ee <- function(beta) {
      rowSums(sapply(seq_len(n), function(i) {
        S_eff(beta, y[i], w[i], delta[i], z_row_at(i), x_grid)
      }))
    }
  }

  ##### ----- Solve + sandwich
  sol <- nleqslv::nleqslv(beta_init, ee)
  beta_hat <- as.numeric(sol$x)

  PSI <- sapply(seq_len(n), function(i) S_eff(beta_hat, y[i], w[i], delta[i], z_row_at(i), x_grid))
  V_hat <- (PSI %*% t(PSI)) / n
  J_sum <- Reduce(`+`, lapply(seq_len(n), function(i) {
    pracma::jacobian(function(b) S_eff(b, y[i], w[i], delta[i], z_row_at(i), x_grid), beta_hat)
  }))
  J_hat <- J_sum / n
  J_inv <- solve(J_hat)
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

  list(
    coef  = beta_hat,
    cov   = cov_bt,
    se    = se_bt,
    PSI   = PSI,
    J_hat = J_hat
  )
}
