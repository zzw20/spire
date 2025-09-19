#' Test for noninformative covariate censoring
#'
#' Uses cc()/ipw()/spire() and mle() from the package to test
#'   H0: C is independent of X given Z
#'
#' Set compare_with to:
#'   - "cc"    : CC vs MLE
#'   - "ipw"   : IPW vs MLE
#'   - "spire" : SPIRE vs MLE
#'
#' Returns chisq, df, p-value, and (for convenience) the two estimates and their
#' sandwich pieces with names matching the comparison mode.
#'
#' @export
noninfo_test <- function(
    y, w, delta, z,
    beta_init,
    S_beta_fun,
    mle_args   = list(),
    cc_args    = list(),
    ipw_args   = list(),
    spire_args = list(),
    compare_with = c("cc", "ipw", "spire")
) {
  compare_with <- match.arg(compare_with)

  if (!requireNamespace("MASS", quietly = TRUE)) {
    stop("Please install 'MASS' (used for ginv fallback if a Jacobian is singular).")
  }

  n <- length(y)

  # Always fit MLE as the "second" estimator
  fit_mle <- do.call(
    mle,
    c(list(y=y, w=w, delta=delta, z=z,
           beta_init=beta_init, S_beta_fun=S_beta_fun),
      mle_args)
  )

  # Fit the "first" estimator depending on compare_with
  if (compare_with == "cc") {
    fit_first <- do.call(
      cc,
      c(list(y=y, w=w, delta=delta, z=z,
             beta_init=beta_init, S_beta_fun=S_beta_fun),
        cc_args)
    )
    first_label <- "cc"
  } else if (compare_with == "ipw") {
    fit_first <- do.call(
      ipw,
      c(list(y=y, w=w, delta=delta, z=z,
             beta_init=beta_init, S_beta_fun=S_beta_fun),
        ipw_args)
    )
    first_label <- "ipw"
  } else { # compare_with == "spire"
    fit_first <- do.call(
      spire,
      c(list(y=y, w=w, delta=delta, z=z,
             beta_init=beta_init, S_beta_fun=S_beta_fun),
        spire_args)
    )
    first_label <- "spire"
  }

  # Extract pieces
  beta_1  <- as.numeric(fit_first$coef)
  beta_2  <- as.numeric(fit_mle$coef)
  PSI_1   <- fit_first$PSI
  PSI_2   <- fit_mle$PSI
  J_1     <- fit_first$J_hat
  J_2     <- fit_mle$J_hat

  # Safe inverse (coerce to numeric matrix if needed)
  solve_safe <- function(A) {
    A <- as.matrix(A)
    out <- try(solve(A), silent=TRUE)
    if (inherits(out, "try-error")) MASS::ginv(A) else out
  }

  # Meat terms
  V_1    <- PSI_1 %*% t(PSI_1) / n
  V_2    <- PSI_2 %*% t(PSI_2) / n
  V_12   <- PSI_1 %*% t(PSI_2) / n

  J1_inv <- solve_safe(J_1)
  J2_inv <- solve_safe(J_2)

  Var_1     <- J1_inv %*% V_1  %*% t(J1_inv)
  Var_2     <- J2_inv %*% V_2  %*% t(J2_inv)
  Cov_12    <- J1_inv %*% V_12 %*% t(J2_inv)

  # Covariance of the difference (first - mle)
  V_diff <- Var_1 + Var_2 - Cov_12 - t(Cov_12)

  beta_diff <- beta_1 - beta_2
  Vinv <- solve_safe(V_diff)

  chisq <- as.numeric(n * t(beta_diff) %*% Vinv %*% beta_diff)
  df    <- length(beta_diff)
  pval  <- stats::pchisq(chisq, df=df, lower.tail=FALSE)

  # Assemble outputs with names matching the mode
  if (first_label == "cc") {
    out <- list(
      chisq   = chisq,
      df      = df,
      p_value = pval,
      beta_cc   = beta_1,
      beta_mle  = beta_2,
      Var_cc    = Var_1,
      Var_mle   = Var_2,
      Cov_cc_mle = Cov_12
    )
  } else if (first_label == "ipw") {
    out <- list(
      chisq   = chisq,
      df      = df,
      p_value = pval,
      beta_ipw   = beta_1,
      beta_mle   = beta_2,
      Var_ipw    = Var_1,
      Var_mle    = Var_2,
      Cov_ipw_mle = Cov_12
    )
  } else {
    out <- list(
      chisq   = chisq,
      df      = df,
      p_value = pval,
      beta_spire   = beta_1,
      beta_mle     = beta_2,
      Var_spire    = Var_1,
      Var_mle      = Var_2,
      Cov_spire_mle = Cov_12
    )
  }

  out
}
