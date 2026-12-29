functions {
  real ln3_lpdf(real y, real xi, real sigma, real kappa) {
    real t;
    real z;
    if (sigma <= 0) {
      return negative_infinity();
    }
    // Limit case: kappa -> 0 gives a normal distribution
    if (fabs(kappa) < 1e-8) {
      return normal_lpdf(y | xi, sigma);
    }
    t = 1 - kappa * (y - xi) / sigma;
    if (t <= 0) {
      return negative_infinity();
    }
    z = -log(t) / kappa;
    // density = phi(z) * dz/dy
    // dz/dy = exp(kappa*z) / sigma
    return normal_lpdf(z | 0, 1) + kappa * z - log(sigma);
  }

  real ln3_lcdf(real y, real xi, real sigma, real kappa) {
    real t;
    real z;
    if (sigma <= 0) {
      return negative_infinity();
    }
    // Limit case: kappa -> 0 gives a normal distribution
    if (fabs(kappa) < 1e-8) {
      return normal_lcdf(y | xi, sigma);
    }
    t = 1 - kappa * (y - xi) / sigma;
    if (t <= 0) {
      if (kappa > 0) {
        // y is above the upper bound of the support: F(y) = 1
        return 0;
      } else {
        // y is below the lower bound of the support: F(y) = 0
        return negative_infinity();
      }
    }
    z = -log(t) / kappa;
    return normal_lcdf(z | 0, 1);
  }
}

data {
  int<lower=0> n_exact;
  array[n_exact] real y_exact;

  int<lower=0> n_interval;
  array[n_interval] real y_lower;
  array[n_interval] real y_upper;

  int<lower=0> n_threshold;
  array[n_threshold] real threshold;
  array[n_threshold] int<lower=0> n_below;

  // Prior hyperparameters
  real xi_prior_mean;
  real<lower=0> xi_prior_sd;
  real log_sigma_prior_mean;
  real<lower=0> log_sigma_prior_sd;
  real kappa_prior_mean;
  real<lower=0> kappa_prior_sd;

  // impr_prior = 0: all proper priors
  // impr_prior = 1: improper flat priors for xi and log_sigma
  int<lower=0, upper=1> impr_prior;

  // prior_only = 0: posterior sampling
  // prior_only = 1: prior sampling only
  int<lower=0, upper=1> prior_only;

  // only positive flows allowed?
  int<lower=0, upper=1> positive_flows;
}

parameters {
  real xi;
  real log_sigma;
  real kappa;
}

transformed parameters {
  real<lower=0> sigma;
  sigma = exp(log_sigma);
}

model {
  // Priors
  if (impr_prior == 0) {
    xi ~ normal(xi_prior_mean, xi_prior_sd);
    log_sigma ~ normal(log_sigma_prior_mean, log_sigma_prior_sd);
    kappa ~ normal(kappa_prior_mean, kappa_prior_sd);
  } else {
    // xi and log_sigma have implicit improper flat priors
    kappa ~ normal(kappa_prior_mean, kappa_prior_sd);
  }
  if (prior_only == 0) {
    // Exact observations
    if (n_exact > 0) {
      for (i in 1:n_exact) {
        target += ln3_lpdf(y_exact[i] | xi, sigma, kappa);
      }
    }
    // Interval-censored observations
    if (n_interval > 0) {
      for (i in 1:n_interval) {
        target += log_diff_exp(ln3_lcdf(y_upper[i] | xi, sigma, kappa), ln3_lcdf(y_lower[i] | xi, sigma, kappa));
      }
    }
    // Threshold-censored periods
    if (n_threshold > 0) {
      for (i in 1:n_threshold) {
        if (positive_flows == 1) {
          target += n_below[i] * log_diff_exp(ln3_lcdf(threshold[i] | xi, sigma, kappa), ln3_lcdf(0 | xi, sigma, kappa));
        } else { 
          target += n_below[i] * ln3_lcdf(threshold[i] | xi, sigma, kappa);
        }
      }
    }
  }
}
