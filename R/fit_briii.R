# Fit a Burr type III distribution with censored observations.
fit_briii <- function(exact=numeric(0), intervals=NULL, thresholds=NULL,
                      prior=NULL, iter=2000, chains=4,
                      warmup=floor(iter / 2), seed=NULL,
                      control=list(adapt_delta=0.95), ...) {
  data <- .hfb_data(exact, intervals, thresholds)
  if (any(data$y_exact <= 0)) {
    stop("Burr III exact discharges must be positive; censor zeros instead.")
  }
  if (any(data$y_lower < 0) || any(data$threshold < 0)) {
    stop("Burr III interval lower bounds and censoring thresholds must be nonnegative.")
  }
  defaults <- list(log_sigma_prior_mean=0, log_sigma_prior_sd=10,
                   kappa1_prior_mean=0, kappa1_prior_sd=10,
                   kappa2_prior_mean=0, kappa2_prior_sd=10)
  data <- c(data, .hfb_priors(defaults, prior),
            list(impr_prior=0L, prior_only=0L, positive_flows=0L))
  .hfb_sample("briii", data, iter, chains, warmup, seed, control, ...)
}
