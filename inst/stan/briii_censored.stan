functions {
  real briii_lpdf(real y, real sigma, real kappa1, real kappa2) {
    real log_xs;
    real log_a;
    real log_term;
    if (sigma <= 0 || kappa1 <= 0 || kappa2 <= 0) {
      return negative_infinity();
    }
    if (y <= 0) {
      return negative_infinity();
    }
    log_xs = log(y) - log(sigma);
    log_a = -log(kappa1) - log_xs / kappa2;
    log_term = log1p_exp(log_a);
    return -log(sigma)
           + (-kappa1 * kappa2 - 1) * log_term
           + (-1 / kappa2 - 1) * log_xs;
  }

  real briii_lcdf(real y, real sigma, real kappa1, real kappa2) {
    real log_xs;
    real log_a;
    real log_term;
    if (sigma <= 0 || kappa1 <= 0 || kappa2 <= 0) {
      return negative_infinity();
    }
    if (y <= 0) {
      // Burr III has support x > 0, so F(y)=0 for y <= 0
      return negative_infinity();
    }
    log_xs = log(y) - log(sigma);
    log_a = -log(kappa1) - log_xs / kappa2;
    log_term = log1p_exp(log_a);
    return -kappa1 * kappa2 * log_term;
  }
}

data {
  int<lower=0> n_exact;
  array[n_exact] real<lower=0> y_exact;

  int<lower=0> n_interval;
  array[n_interval] real<lower=0> y_lower;
  array[n_interval] real<lower=0> y_upper;

  int<lower=0> n_threshold;
  array[n_threshold] real<lower=0> threshold;
  array[n_threshold] int<lower=0> n_below;

  // Prior hyperparameters
  real log_sigma_prior_mean;
  real<lower=0> log_sigma_prior_sd;
  real kappa1_prior_mean;
  real<lower=0> kappa1_prior_sd;
  real kappa2_prior_mean;
  real<lower=0> kappa2_prior_sd;

  // impr_prior = 0: all proper priors
  // impr_prior = 1: improper flat prior for log_sigma
  int<lower=0, upper=1> impr_prior;

  // prior_only = 0: posterior sampling
  // prior_only = 1: prior sampling only
  int<lower=0, upper=1> prior_only;

  // only positive flows allowed? (not really needed)
  int<lower=0, upper=1> positive_flows;
}

parameters {
  real log_sigma;
  real<lower=0> kappa1;
  real<lower=0> kappa2;
}

transformed parameters {
  real<lower=0> sigma;
  sigma = exp(log_sigma);
}

model {
  // Priors
  if (impr_prior == 0) {
    log_sigma ~ normal(log_sigma_prior_mean, log_sigma_prior_sd);
    kappa1 ~ normal(kappa1_prior_mean, kappa1_prior_sd);
    kappa2 ~ normal(kappa2_prior_mean, kappa2_prior_sd);
  } else {
    // log_sigma has implicit improper flat prior
    kappa1 ~ normal(kappa1_prior_mean, kappa1_prior_sd);
    kappa2 ~ normal(kappa2_prior_mean, kappa2_prior_sd);
  }
  if (prior_only == 0) {
    // Exact observations
    if (n_exact > 0) {
      for (i in 1:n_exact) {
        target += briii_lpdf(y_exact[i] | sigma, kappa1, kappa2);
      }
    }
    // Interval-censored observations
    if (n_interval > 0) {
      for (i in 1:n_interval) {
        target += log_diff_exp(briii_lcdf(y_upper[i] | sigma, kappa1, kappa2), briii_lcdf(y_lower[i] | sigma, kappa1, kappa2));
      }
    }
    // Threshold-censored periods
    if (n_threshold > 0) {
      for (i in 1:n_threshold) {
        if (positive_flows == 1) {
          target += n_below[i] * log_diff_exp(briii_lcdf(threshold[i] | sigma, kappa1, kappa2), briii_lcdf(0 | sigma, kappa1, kappa2));
        } else { 
          target += n_below[i] * briii_lcdf(threshold[i] | sigma, kappa1, kappa2);
        }
      }
    }
  }
}
