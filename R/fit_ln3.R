# Fit the LN3 (generalized lognormal-type) model with censored observations.
fit_ln3 <- function(exact=numeric(0), intervals=NULL, thresholds=NULL,
                    prior=NULL, iter=2000, chains=4,
                    warmup=floor(iter / 2), seed=NULL,
                    control=list(adapt_delta=0.95), ...) {
  data <- .hfb_data(exact, intervals, thresholds)
  defaults <- list(xi_prior_mean=0, xi_prior_sd=10000,
                   log_sigma_prior_mean=0, log_sigma_prior_sd=10,
                   kappa_prior_mean=0, kappa_prior_sd=10)
  data <- c(data, .hfb_priors(defaults, prior), 
            list(impr_prior=0L, prior_only=0L, positive_flows=0L))
  .hfb_sample("ln3", data, iter, chains, warmup, seed, control, ...)
}
