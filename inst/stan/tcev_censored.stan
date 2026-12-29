functions {
  real tcev_lcdf(real y, real lambda1, real theta1, real lambda_ast, real theta_ast) {
    real z;
    real log_F;
    z = y / theta1 - log(lambda1);
    log_F = -exp(-z) - lambda_ast * exp(-z / theta_ast);
    return log_F;
  }

  real tcev_lpdf(real y, real lambda1, real theta1, real lambda_ast, real theta_ast) {
    real z;
    real log_F;
    real log_rate;
    if (lambda1 <= 0 || theta1 <= 0 ||
        lambda_ast <= 0 || theta_ast <= 0) {
      return negative_infinity();
    }
    z = y / theta1 - log(lambda1);
    log_F = -exp(-z) - lambda_ast * exp(-z / theta_ast);
    // Density:
    //  f(y) = [1/theta1] * [ exp(-z) + (lambda_ast/theta_ast) exp(-z/theta_ast) ] * F(y)
    log_rate = -log(theta1) + log_sum_exp(-z, log(lambda_ast) - log(theta_ast) - z / theta_ast);
    return log_rate + log_F;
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
  real log_lambda1_prior_mean;
  real<lower=0> log_lambda1_prior_sd;
  real log_theta1_prior_mean;
  real<lower=0> log_theta1_prior_sd;
  real log_lambda_ast_prior_mean;
  real<lower=0> log_lambda_ast_prior_sd;
  real log_theta_ast_prior_mean;
  real<lower=0> log_theta_ast_prior_sd;

  // paper_prior = 0: all normal priors
  // paper_prior = 1: uniform priors in Viglione et al. (2027)
  int<lower=0, upper=1> paper_prior;

  // prior_only = 0: posterior sampling
  // prior_only = 1: prior sampling only
  int<lower=0, upper=1> prior_only;

  // only positive flows allowed?
  int<lower=0, upper=1> positive_flows;
}

parameters {
  real log_lambda1;
  real log_theta1;
  real log_lambda_ast;
  real<lower=0> log_theta_ast;
}

transformed parameters {
  real<lower=0> lambda1;
  real<lower=0> theta1;
  real<lower=0> lambda_ast;
  real<lower=1> theta_ast;
  lambda1 = exp(log_lambda1);
  theta1 = exp(log_theta1);
  lambda_ast = exp(log_lambda_ast);
  theta_ast = exp(log_theta_ast);
}

model {
  // Priors
  if (paper_prior == 0) {
    log_lambda1 ~ normal(log_lambda1_prior_mean, log_lambda1_prior_sd);
    log_theta1 ~ normal(log_theta1_prior_mean, log_theta1_prior_sd);
    log_lambda_ast ~ normal(log_lambda_ast_prior_mean, log_lambda_ast_prior_sd);
    log_theta_ast ~ normal(log_theta_ast_prior_mean, log_theta_ast_prior_sd);  // truncated normal
  } else {
    log_lambda1 ~ uniform(-5, 15);  // after Totaroetal2024JoH
    log_theta1 ~ uniform(-5, 15);  // after Totaroetal2024JoH
    log_lambda_ast ~ uniform(-5, 15);
    log_theta_ast ~ uniform(0, 15);
  }
  if (prior_only == 0) {
    // Exact observations
    if (n_exact > 0) {
      for (i in 1:n_exact) {
        target += tcev_lpdf(y_exact[i] | lambda1, theta1, lambda_ast, theta_ast);
      }
    }
    // Interval-censored observations
    if (n_interval > 0) {
      for (i in 1:n_interval) {
        target += log_diff_exp(tcev_lcdf(y_upper[i] | lambda1, theta1, lambda_ast, theta_ast), tcev_lcdf(y_lower[i] | lambda1, theta1, lambda_ast, theta_ast));
      }
    }
    // Threshold-censored periods
    if (n_threshold > 0) {
      for (i in 1:n_threshold) {
        if (positive_flows == 1) {
          target += n_below[i] * log_diff_exp(tcev_lcdf(threshold[i] | lambda1, theta1, lambda_ast, theta_ast), tcev_lcdf(0 | lambda1, theta1, lambda_ast, theta_ast));
        } else { 
          target += n_below[i] * tcev_lcdf(threshold[i] | lambda1, theta1, lambda_ast, theta_ast);
        }
      }
    }
  }
}
