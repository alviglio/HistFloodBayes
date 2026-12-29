# Synthetic catchment maximum annual floods: predominantly positive annual peaks.
library(HistFloodBayes)
set.seed(2028)
annual <- rgamma(50, shape=5, scale=65)
low_threshold <- 90
exact <- annual[annual >= low_threshold]
intervals <- data.frame(lower=c(400, 460, 530),
                        upper=c(520, 610, 700))
thresholds <- data.frame(threshold=c(low_threshold, 390),
                         n_below=c(sum(annual < low_threshold), 67))

fit <- fit_briii(exact, intervals, thresholds, iter=10000, thin=5, seed=123)
 print(fit, pars=c("sigma", "kappa1", "kappa2"))
# A more informative upper-tail prior, if desired:
fit2 <- fit_briii(exact, intervals, thresholds,
                  prior=list(kappa2_prior_sd=0.3), 
                  iter=10000, thin=1, seed=123)
 print(fit2, pars=c("sigma", "kappa1", "kappa2"))

# For other models:
# fit_gev(exact, intervals, thresholds, iter=10000, seed=123)
# fit_ln3(exact, intervals, thresholds, iter=10000, seed=123)
# fit_tcev(exact, intervals, thresholds, iter=10000, seed=123)  # this does not converge

