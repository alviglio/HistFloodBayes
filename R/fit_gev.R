.hfb_stan_cache <- new.env(parent=emptyenv())

.hfb_data <- function(exact, intervals, thresholds) {
  exact <- as.numeric(exact)
  if (any(!is.finite(exact))) stop("'exact' must contain finite values.")

  if (is.null(intervals)) {
    lo <- hi <- numeric(0)
  } else {
    intervals <- as.data.frame(intervals)
    if (all(c("lower", "upper") %in% names(intervals))) {
      lo <- as.numeric(intervals$lower)
      hi <- as.numeric(intervals$upper)
    } else if (ncol(intervals) == 2L) {
      lo <- as.numeric(intervals[[1L]])
      hi <- as.numeric(intervals[[2L]])
    } else {
      stop("'intervals' needs columns 'lower' and 'upper'.")
    }
    if (any(!is.finite(lo)) || any(!is.finite(hi)) || any(lo >= hi)) {
      stop("All interval bounds must be finite, with lower < upper.")
    }
  }

  if (is.null(thresholds)) {
    threshold <- numeric(0)
    n_below <- integer(0)
  } else {
    thresholds <- as.data.frame(thresholds)
    if (!all(c("threshold", "n_below") %in% names(thresholds))) {
      stop("'thresholds' needs columns 'threshold' and 'n_below'.")
    }
    threshold <- as.numeric(thresholds$threshold)
    count <- as.numeric(thresholds$n_below)
    if (any(!is.finite(threshold)) || any(!is.finite(count)) ||
        any(count < 0) || any(count != floor(count))) {
      stop("Thresholds must be finite; 'n_below' must be nonnegative integers.")
    }
    n_below <- as.integer(count)
    if (anyNA(n_below)) stop("'n_below' contains values too large for Stan.")
    # Zero-count blocks add no information and can produce 0 * (-Inf).
    keep <- n_below > 0L
    threshold <- threshold[keep]
    n_below <- n_below[keep]
  }

  if (length(exact) + length(lo) + sum(n_below) == 0L) {
    stop("Provide at least one exact, interval-censored or threshold-censored observation.")
  }
  
  list(n_exact=length(exact),
       y_exact=array(exact, dim=length(exact)),
       n_interval=length(lo),
       y_lower=array(lo, dim=length(lo)),
       y_upper=array(hi, dim=length(hi)),
       n_threshold=length(threshold),
       threshold=array(threshold, dim=length(threshold)),
       n_below=array(n_below, dim=length(n_below)))
}

.hfb_priors <- function(defaults, prior) {
  if (is.null(prior)) return(defaults)
  if (!is.list(prior) || is.null(names(prior)) ||
      anyNA(names(prior)) || any(names(prior) == "")) {
    stop("'prior' must be a named list.")
  }
  bad <- setdiff(names(prior), names(defaults))
  if (length(bad)) stop("Unknown prior parameters: ", paste(bad, collapse=", "))
  defaults[names(prior)] <- prior
  if (!all(vapply(defaults, function(v) is.numeric(v) && length(v) == 1L &&
                  is.finite(v), logical(1L)))) {
    stop("All prior hyperparameters must be finite numeric scalars.")
  }
  sds <- grep("_sd$", names(defaults))
  if (any(unlist(defaults[sds], use.names=FALSE) <= 0)) {
    stop("All prior standard deviations must be positive.")
  }
  defaults
}

.hfb_sample <- function(model, data, iter, chains, warmup, seed, control, ...) {
  if (!requireNamespace("rstan", quietly=TRUE)) {
    stop("Install 'rstan' and configure a working C++ toolchain first.")
  }
  filename <- system.file("stan", paste0(model, "_censored.stan"),
                          package="HistFloodBayes", mustWork=TRUE)
  if (!exists(model, envir=.hfb_stan_cache, inherits=FALSE)) {
    compiled <- rstan::stan_model(filename, model_name=paste0("hfb_", model))
    assign(model, compiled, envir=.hfb_stan_cache)
  }
  args <- list(object=get(model, envir=.hfb_stan_cache), data=data,
               iter=iter, chains=chains, warmup=warmup, control=control)
  if (!is.null(seed)) args$seed <- seed
  args <- c(args, list(...))
  do.call(rstan::sampling, args)
}

# Fit a GEV distribution using exact and censored annual maxima.
# See ?fit_gev for input conventions and default priors.
fit_gev <- function(exact=numeric(0), intervals=NULL, thresholds=NULL,
                    prior=NULL, iter=2000, chains=4,
                    warmup=floor(iter / 2), seed=NULL,
                    control=list(adapt_delta=0.95), ...) {
  data <- .hfb_data(exact, intervals, thresholds)
  defaults <- list(xi_prior_mean=0, xi_prior_sd=10000,
                   log_sigma_prior_mean=0, log_sigma_prior_sd=10,
                   kappa_prior_mean=0, kappa_prior_sd=10)
  data <- c(data, .hfb_priors(defaults, prior), 
            list(impr_prior=0L, prior_only=0L, positive_flows=0L))
  .hfb_sample("gev", data, iter, chains, warmup, seed, control, ...)
}
