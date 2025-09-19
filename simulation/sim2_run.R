###############################################################################
###############################################################################

# Run Simulation 2

# Zhewei Zhang

# Purpose: run simulations comparing methods under misspecification in the beta setting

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

z1.par <- c(3.5383,11.4963)

# define simulation function ----------------------------------------------

sim2 <- function(n, seed) {

  # generate data ---------------------------------------------------------
  set.seed(seed)

  ## generate z1 and z2
  z1 <- rbeta(n,z1.par[1],z1.par[2])
  z2 <- rbinom(n,1,0.5)
  z <- cbind(z1,z2)

  ## generate c
  alpha.c <- 0.3+z1
  beta.c <- 1.1+z2
  c <- rbeta(n,alpha.c,beta.c)

  ## generate x
  alpha.x <- 1.6+5*c
  beta.x <- 2+z1+z2
  x <- rbeta(n,alpha.x,beta.x)

  cens.rate <- mean(c <= x)

  w <- pmin(c, x)
  delta <- as.numeric(x <= c)

  ## generate y
  beta0 <- 1.3
  beta1 <- -1.8
  beta2 <- -1.5
  beta3 <- 0.1
  beta4 <- 0.2
  y <- beta0 + beta1*x + beta2*z1 + beta3*z2+beta4*x*z2+rnorm(n,sd=1)
  beta <- c(beta0,beta1,beta2,beta3,beta4,1)
  beta_names <- c("beta0","beta1","beta2","beta3","beta4","sigma2")

  # outcome model ---------------------------------------------------

  f_y_xz <- function(beta,y,x,z){
    eta <- beta[1]+beta[2]*x+beta[3]*z[1]+beta[4]*z[2]+beta[5]*x*z[2]
    dnorm(y, mean = eta, sd=sqrt(beta[6]))
  }

  S.beta.f <- function(beta,y,x,z){
    res1 <- (y-beta[1]-beta[2]*x-beta[3]*z[1]-beta[4]*z[2]-beta[5]*x*z[2])/beta[6]
    res2 <- res1*x
    res3 <- res1*z[1]
    res4 <- res1*z[2]
    res5 <- res1*x*z[2]
    res6 <- -1/(2*beta[6])+(y-beta[1]-beta[2]*x-beta[3]*z[1]-beta[4]*z[2]-beta[5]*x*z[2])^2/(2*beta[6]^2)

    c(res1,res2,res3,res4,res5,res6)
  }


  # working models ---------------------------------------------------

  f_x_cz_true <- function(x,c,z) {
    dbeta(x,1.6+5*c,2+z[1]+z[2])
  }

  pr_cxz <- function(x, z){
    integrate(function(c) f_x_cz_true(x,c,z)*dbeta(c,0.3+z[1],1.1+z[2]),lower = 0, upper = 1)$value/integrate(function(c) f_x_cz_true(x,c,z)*dbeta(c,0.3+z[1],1.1+z[2]), lower = x,upper = 1)$value
  }

  f_x_cz_unif <- function(x, c, z) 1

  pr_cxz_unif <- function(x, z){
    1-pbeta(x,0.3+z[1],1.1+z[2])
  }

  pr_cxz_km <- function(x, z){
    1-pbeta(x,0.3+z[1],1.1+z[2])
  }

  # fit all estimators -----------------------------------------------

  ## true working model
  cc_true <- spire::cc(y=y, w=w, delta=delta, z=z, beta_init = beta, S_beta_fun = S.beta.f)
  ipw_true <- spire::ipw(y=y, w=w, delta=delta, z=z, pr_fun = pr_cxz, beta_init = beta, S_beta_fun = S.beta.f)
  mle_true <- spire::mle(y=y, w=w, delta=delta, z=z, f_x_cz = f_x_cz_true, f_y_xz = f_y_xz,  beta_init = beta,
                         S_beta_fun = S.beta.f, method="continuous", upper = 1)
  spire_true <- spire::spire(y=y, w=w, delta=delta, z=z, beta_init=beta, m=20, x_grid_range = c(min(w), 0.9999), f_x_cz = f_x_cz_true,
                              f_y_xz = f_y_xz, S_beta_fun = S.beta.f, method = "continuous", upper = 1)

  ## uniform working model
  cc_unif <- spire::cc(y=y, w=w, delta=delta, z=z, beta_init = beta, S_beta_fun = S.beta.f)
  ipw_unif <- spire::ipw(y=y, w=w, delta=delta, z=z, pr_fun = pr_cxz_unif, beta_init = beta, S_beta_fun = S.beta.f)
  mle_unif <- spire::mle(y=y, w=w, delta=delta, z=z, f_x_cz = f_x_cz_unif, f_y_xz = f_y_xz,  beta_init = beta, S_beta_fun = S.beta.f, method="discrete",
                         m = 20, x_grid_range = c(0,1))
  spire_unif <- spire::spire(y=y, w=w, delta=delta, z=z, beta_init=beta, m=20, x_grid_range = c(min(w), 0.9999), f_x_cz = f_x_cz_unif,
                              f_y_xz = f_y_xz, S_beta_fun = S.beta.f, upper = 1)

  ## Kaplan-Meier working model
  cc_km <- spire::cc(y=y, w=w, delta=delta, z=z, beta_init = beta, S_beta_fun = S.beta.f)
  ipw_km <- spire::ipw(y=y, w=w, delta=delta, z=z, pr_fun = pr_cxz_km, beta_init = beta, S_beta_fun = S.beta.f)
  mle_km <- spire::mle(y=y, w=w, delta=delta, z=z,  f_y_xz = f_y_xz,  beta_init = beta, S_beta_fun = S.beta.f, method="KM",
                       h = 0.05, l = 20)
  spire_km <- spire::spire(y=y, w=w, delta=delta, z=z,  f_y_xz = f_y_xz,  beta_init = beta, S_beta_fun = S.beta.f, method="KM",
                           h_z1 = 0.05, h_x=0.05,l = 20, m=20, x_grid_range = c(0,1))



  # tidy results ------------------------------------------------------
  pack <- function(est, est_name, model_label) {
    tibble(
      estimator     = est_name,
      working_model = model_label,
      param         = beta_names,
      estimate      = unname(est$coef),
      se            = unname(est$se)
    )
  }

  res <- bind_rows(
    # true working model
    pack(cc_true,    "cc",    "true"),
    pack(ipw_true,   "ipw",   "true"),
    pack(mle_true,   "mle",   "true"),
    pack(spire_true, "spire", "true"),

    # uniform working model
    pack(cc_unif,    "cc",    "uniform"),
    pack(ipw_unif,   "ipw",   "uniform"),
    pack(mle_unif,   "mle",   "uniform"),
    pack(spire_unif, "spire", "uniform"),

    # KM working model
    pack(cc_km,      "cc",    "KM"),
    pack(ipw_km,     "ipw",   "KM"),
    pack(mle_km,     "mle",   "KM"),
    pack(spire_km,   "spire", "KM")
  ) %>%
    mutate(
      n     = n,
      seed  = seed,
      diffx = diffx
    )

  res
}

# run 1000 reps -------------------------------------------------------

## adjust n, n_runs as needed
n_runs <- 1000
n  <- 3000

results <- map_dfr(seq_len(n_runs), function(r) {
  tryCatch(
    sim2(n = n, seed = r),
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













