# Synthetic ephemeral river.
# Typical use: 60 years of instrumental annual maxima, historical flood
# discharge intervals, and years without a historically perceived flood.
library(HistFloodBayes)
set.seed(2027)
annual <- c(rep(0, 18), rgamma(34, shape=0.8, scale=90),
            450 + rexp(8, rate=1/700))
annual <- sample(annual)
low_threshold <- 10
exact <- annual[annual >= low_threshold]
intervals <- data.frame(lower=c(650, 950, 1300),
                        upper=c(1050, 1600, 2400))
thresholds <- data.frame(threshold=c(low_threshold, 700, 1100),
                         n_below=c(sum(annual < low_threshold), 75, 140))

# Compilation can be slow on first use; increase iter for scientific analyses.
fit <- fit_gev(exact, intervals, thresholds, iter=10000, seed=123)
 print(fit, pars=c("xi", "sigma", "kappa"))
# For other models:
# fit_ln3(exact, intervals, thresholds, iter=10000, seed=123)
# fit_briii(exact, intervals, thresholds, iter=10000, seed=123)
# fit_tcev(exact, intervals, thresholds, iter=10000, seed=123)
