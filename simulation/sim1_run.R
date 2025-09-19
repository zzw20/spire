###############################################################################
###############################################################################

# Run Simulation 1

# Zhewei Zhang

# Purpose: run simulations comparing methods under misspecification in the normal setting

###############################################################################
###############################################################################

# prep workspace ----------------------------------------------------------

rm(list = ls())

library(MASS)
library(dplyr)
library(tibble)
library(purrr)
library(tidyr)

# simulation parameters ---------------------------------------------------

diffx_vec <- c(0.75, 0, -0.3, -0.5) # elements in diffx_vec corresponds to 10%, 50%, 70%, and 80% censoring rate repectively

# define simulation function ----------------------------------------------

sim1 <- function(n, seed, diffx) {

  # generate data ---------------------------------------------------------
  set.seed(seed)

  z <- rbinom(n, 1, 0.5)
  c <- runif(n, min = z - 0.5, max = z + 0.5)
  x <- rnorm(n, mean = c - diffx, sd = sqrt(z + 1) / 2)

  cens.rate <- mean(c <= x)

  w     <- pmin(c, x)
  delta <- as.numeric(x <= c)

  beta0 <- 0.5; beta1 <- 0.2; beta2 <- -0.2
  y <- beta0 + beta1 * x + beta2 * z + rnorm(n)
  beta <- c(beta0, beta1, beta2)
  beta_names <- c("beta0","beta1","beta2")

  # outcome model ---------------------------------------------------

  f_y_xz <- function(beta,y,x,z){
    eta <- beta[1]+beta[2]*x+beta[3]*z
    dnorm(y, mean = eta, sd=1)
  }

  S.beta.f <- function(beta,y,x,z){
    res1 <- y-beta[1]-beta[2]*x-beta[3]*z
    res2 <- res1*x
    res3 <- res1*z
    c(res1,res2,res3)
  }

  # working models ---------------------------------------------------
  f_x_cz_true <- function(x, c, z) {
    dnorm(x, mean = c - diffx, sd = 0.5 * sqrt(z + 1))
  }

  pr_cxz <- function(x, z){
    lo <- pmax(z - 0.5, x)
    norm.xz <- pnorm(z + 0.5, mean = x + diffx, sd = sqrt(z + 1) / 2) -
      pnorm(z - 0.5, mean = x + diffx, sd = sqrt(z + 1) / 2)
    (pnorm(z + 0.5, mean = x + diffx, sd = sqrt(z + 1) / 2) -
        pnorm(lo,        mean = x + diffx, sd = sqrt(z + 1) / 2)) / norm.xz
  }

  pr_cxz_unif <- function(x, z){
    lo <- pmax(z - 0.5, x)
    z + 0.5 - lo
  }

  # fit all estimators -----------------------------------------------

  ## true working models
  cc_true <- spire::cc(y=y, w=w, delta=delta, z=z, beta_init = beta, S_beta_fun = S.beta.f)
  ipw_true <- spire::ipw(y=y, w=w, delta=delta, z=z, pr_fun = pr_cxz, beta_init = beta, S_beta_fun = S.beta.f)
  mle_true <- spire::mle(y=y, w=w, delta=delta, z=z, f_x_cz = f_x_cz_true, f_y_xz = f_y_xz,  beta_init = beta,
                         S_beta_fun = S.beta.f, method="continuous")
  spire_true  <- spire::spire(y, w, delta, z, beta_init = beta, f_x_cz = f_x_cz_true,
                              f_y_xz = f_y_xz, S_beta_fun = S.beta.f, m = 30,
                              x_grid_range = c(mean(x) - 3*sd(x), mean(x) + 3*sd(x)),
                              method = "continuous")

  ## uniform working models
  f_x_cz_unif <- function(x, c, z) 1

  cc_unif <- spire::cc (y, w, delta, z, beta_init = beta, S_beta_fun = S.beta.f)
  ipw_unif <- spire::ipw(y, w, delta, z, pr_fun = pr_cxz_unif, beta_init = beta, S_beta_fun = S.beta.f)
  mle_unif <- spire::mle(y, w, delta, z, f_x_cz = f_x_cz_unif,
                            beta_init = beta, method = "discrete",
                            m = 30, f_y_xz = f_y_xz, S_beta_fun = S.beta.f,
                            x_grid_range = c(mean(x) - 3*sd(x), mean(x) + 3*sd(x)))
  spire_unif  <- spire::spire(y, w, delta, z, beta_init = beta, f_x_cz = f_x_cz_unif,
                              m = 30, f_y_xz = f_y_xz, S_beta_fun = S.beta.f,
                              x_grid_range = c(mean(x) - 3*sd(x), mean(x) + 3*sd(x)),
                              method = "discrete")

  # tidy results ------------------------------------------------------
  pack <- function(est, est_name, model_label) {
    tibble(
      estimator = est_name,
      working_model = model_label,
      param = beta_names,
      estimate = unname(est$coef),
      se = unname(est$se)
    )
  }

  res <- bind_rows(
    pack(cc_true,    "cc",    "true"),
    pack(ipw_true,   "ipw",   "true"),
    pack(mle_true,   "mle",   "true"),
    pack(spire_true, "spire", "true"),
    pack(cc_unif,    "cc",    "uniform"),
    pack(ipw_unif,   "ipw",   "uniform"),
    pack(mle_unif,   "mle",   "uniform"),
    pack(spire_unif, "spire", "uniform")
  ) %>%
    mutate(
      n = n,
      seed = seed,
      diffx = diffx,
    )

  res
}

# run 1000 reps -------------------------------------------------------

## adjust n, diffx as needed
n_runs <- 1000
n  <- 1000

for (diffx in diffx_vec) {
  results <- map_dfr(seq_len(n_runs), function(r) {
    tryCatch(
      sim1(n = n, seed = r, diffx = diffx_val),
      error = function(e) {
        message("rep ", r, " failed: ", e$message)
        NULL
      }
    )
  })

  summary_tbl <- results %>%
    group_by(estimator, working_model, param) %>%
    summarise(
      mean_est = mean(estimate, na.rm = TRUE),
      mean_se  = mean(se, na.rm = TRUE),
      emp_sd   = sd(estimate, na.rm = TRUE),
      .groups = "drop"
    )
  summary_tbl
}












