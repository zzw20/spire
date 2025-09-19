###############################################################################
# Run Simulation 3  — rejection rate at 5% level (cc, ipw, spire)
###############################################################################

rm(list = ls())

library(MASS)
library(dplyr)
library(tibble)
library(purrr)
library(tidyr)

# ---- simulation parameters ---------------------------------------------------
alpha_x <- c(0, rep(1, 8))
diff_x  <- c(-1.3, -0.9, -0.7, -0.5, -0.32, -0.25, -0.13, -0.06, -0.03)
sigma_x <- c(2, 1.1, 1.5, 2, 3, 4, 8, 16, 35)

# ---- one run: return chisq for cc, ipw, spire --------------------------------
sim1 <- function(n, seed, diffx_idx) {
  set.seed(seed)

  # pick parameter set by index
  alpha <- alpha_x[diffx_idx]
  diff  <- diff_x[diffx_idx]
  sigma <- sigma_x[diffx_idx]

  # data
  z <- rbinom(n, 1, 0.5)
  c <- runif(n, min = z - 1, max = z + 1)
  x <- rnorm(n, mean = alpha * c - diff, sd = sqrt(z + 1) / sigma)

  w     <- pmin(c, x)
  delta <- as.numeric(x <= c)

  # outcome model
  beta0 <- 0.5; beta1 <- 0.2; beta2 <- -0.2
  y <- beta0 + beta1*x + beta2*z + rnorm(n)
  beta <- c(beta0, beta1, beta2)

  f_y_xz <- function(beta, y, x, z) {
    eta <- beta[1] + beta[2]*x + beta[3]*z
    dnorm(y, mean = eta, sd = 1)
  }
  S.beta.f <- function(beta, y, x, z) {
    res1 <- y - beta[1] - beta[2]*x - beta[3]*z
    c(res1, res1*x, res1*z)
  }

  # working models
  f_x_z <- function(x, c, z) {
    (pnorm(z+1, mean = x + diff, sd = sqrt(z+1)/sigma) -
       pnorm(z-1, mean = x + diff, sd = sqrt(z+1)/sigma)) / 2
  }
  pr_xz <- function(x, z) {
    lo <- pmax(z - 1, x)
    (z + 1 - lo) / 2
  }

  # --- noninformativeness tests
  tst_cc <- noninfo_test(
    y=y, w=w, delta=delta, z=z,
    beta_init = beta,
    S_beta_fun = S.beta.f,
    compare_with = "cc",
    mle_args = list(f_y_xz = f_y_xz, f_x_cz = f_x_z, method = "continuous")
  )

  tst_ipw <- noninfo_test(
    y=y, w=w, delta=delta, z=z,
    beta_init = beta,
    S_beta_fun = S.beta.f,
    compare_with = "ipw",
    ipw_args = list(pr_fun = pr_xz),
    mle_args = list(f_y_xz = f_y_xz, f_x_cz = f_x_z, method = "continuous")
  )

  tst_spire <- noninfo_test(
    y=y, w=w, delta=delta, z=z,
    beta_init = beta,
    S_beta_fun = S.beta.f,
    compare_with = "spire",
    spire_args = list(
      f_y_xz = f_y_xz,
      method = "continuous",
      f_x_cz = f_x_z,
      m = 30,
      x_grid_range = c(mean(x)-3*sd(x), mean(x)+3*sd(x))
    ),
    mle_args = list(f_y_xz = f_y_xz, f_x_cz = f_x_z, method = "continuous")
  )

  # return the three chi-square stats
  c(cc = tst_cc$chisq, ipw = tst_ipw$chisq, spire = tst_spire$chisq)
}

# ---- run many reps & compute rejection rates ---------------------------------
n_runs <- 1000
n      <- 3500
alpha  <- 0.05
df     <- 3
crit   <- qchisq(1 - alpha, df = df)

# choose which parameter setting to test (index 1..length(diff_x))
diffx_idx <- 1

chisq_mat <- matrix(NA_real_, nrow = n_runs, ncol = 3,
                    dimnames = list(NULL, c("cc","ipw","spire")))

for (r in 1:n_runs) {
  chisq_mat[r, ] <- sim1(n = n, seed = r, diffx_idx = diffx_idx)
}

rej_rates <- colMeans(chisq_mat > crit)

rej_rates
# named vector with rejection rates for cc, ipw, spire
