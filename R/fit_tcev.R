# Fit a TCEV distribution with censored observations.
# Uses the fixed uniform priors on log reduced parameters from the paper.
fit_tcev <- function(exact=numeric(0), intervals=NULL, thresholds=NULL,
                     iter=2000, chains=4,
                     warmup=floor(iter / 2), seed=NULL,
                     control=list(adapt_delta=0.95), ...) {
  data <- .hfb_data(exact, intervals, thresholds)
  data <- c(data, list(log_lambda1_prior_mean=0, log_lambda1_prior_sd=10,
                       log_theta1_prior_mean=0, log_theta1_prior_sd=10,
                       log_lambda_ast_prior_mean=0, log_lambda_ast_prior_sd=10,
                       log_theta_ast_prior_mean=0, log_theta_ast_prior_sd=10,
                       paper_prior=1L, prior_only=0L, positive_flows=0L))
  .hfb_sample("tcev", data, iter, chains, warmup, seed, control, ...)
}
