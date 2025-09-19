###############################################################################
###############################################################################

# Run Simulation 4

# Zhewei Zhang

# Purpose: conduct test for noninformative covariate censoring in the beta setting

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

sim4 <- function(n, seed) {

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


  # working models
  f_x_z <- function(x, c, z) {
    (pnorm(z+1, mean = x + diff, sd = sqrt(z+1)/sigma) -
       pnorm(z-1, mean = x + diff, sd = sqrt(z+1)/sigma)) / 2
  }
  pr_xz <- function(x, z) {
    1-pbeta(x,0.3+z[1],1.1+z[2])
  }

  # --- noninformativeness tests
  tst_cc <- noninfo_test(
    y=y, w=w, delta=delta, z=z,
    beta_init = beta,
    S_beta_fun = S.beta.f,
    compare_with = "cc",
    mle_args = list(f_y_xz = f_y_xz, method = "KM", h = 0.05, l=20)
  )

  tst_ipw <- noninfo_test(
    y=y, w=w, delta=delta, z=z,
    beta_init = beta,
    S_beta_fun = S.beta.f,
    compare_with = "ipw",
    ipw_args = list(pr_fun = pr_xz),
    mle_args = list(f_y_xz = f_y_xz, method = "KM", h = 0.05, l=20)
  )

  tst_spire <- noninfo_test(
    y=y, w=w, delta=delta, z=z,
    beta_init = beta,
    S_beta_fun = S.beta.f,
    compare_with = "spire",
    spire_args = list(
      f_y_xz = f_y_xz,
      method = "KM",
      h_z1 = 0.05, h_x=0.05,l = 20, m=20, x_grid_range = c(0,1)),
    mle_args = list(f_y_xz = f_y_xz, method = "KM", h = 0.05, l=20)
  )

  # return the three chi-square stats
  c(cc = tst_cc$chisq, ipw = tst_ipw$chisq, spire = tst_spire$chisq)
}

# ---- run many reps ----------------------------------------------------------
n_runs <- 1000
n      <- 3000
alpha  <- 0.05
df     <- 6   # because your S.beta.f returns 6 scores
crit   <- qchisq(1 - alpha, df = df)

chisq_mat <- matrix(NA_real_, nrow = n_runs, ncol = 3,
                    dimnames = list(NULL, c("cc","ipw","spire")))

for (r in 1:n_runs) {
  chisq_mat[r, ] <- sim1(n = n, seed = r, diffx_idx = diffx_idx)
}

rej_rates <- colMeans(chisq_mat > crit)

rej_rates
# named vector with rejection rates for cc, ipw, spire









