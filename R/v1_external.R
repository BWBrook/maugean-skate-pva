# Future independent scoring against a *frozen* distribution. This file has
# no reader for CKMR data. The caller must establish estimand compatibility
# before supplying a point or interval. It is not sourced by the model.
v1_abs_normal <- function(delta, sd) {
  if (sd == 0) return(abs(delta))
  z <- delta/sd
  2*sd*dnorm(z)+delta*(2*pnorm(z)-1)
}

# CRPS = E|X-y| - E|X-X'|/2. Equal within-component standard deviation.
# The zero-width case is an exact weighted discrete distribution. Coalesce
# repeated point masses and use the weighted order statistic identity.
v1_crps <- function(x, w, obs, sd=0) {
  stopifnot(length(x)==length(w),length(obs)==1L,length(sd)==1L,sd>=0,
            all(is.finite(c(x,w,obs,sd))),all(w>=0),sum(w)>0)
  w <- w/sum(w)
  x0 <- unique(x)
  w <- as.numeric(rowsum(w,match(x,x0),reorder=FALSE))
  i <- order(x0)
  x <- x0[i]
  w <- w[i]
  first <- sum(w*v1_abs_normal(x-obs,sd))
  if (sd==0) {
    half <- sum(w*(x*cumsum(w)-cumsum(w*x)))
  } else {
    half <- .5*sum(w*vapply(x,function(a) sum(w*v1_abs_normal(x-a,sqrt(2)*sd)),numeric(1)))
  }
  stopifnot(first-half>= -1e-10)
  max(0,first-half)
}

# Point error and interval coverage assess predictions of the underlying
# target. A separate log score assesses an uncertain estimate of it. Never
# invent smoothing for survival when the independent standard error is missing.
v1_external_score <- function(ctx,atoms,hyp,mapping,conditioning,target,estimate,
                              lower=NULL,upper=NULL,level=NULL) {
  stopifnot(length(hyp)==1L,hyp %in% c(.V1_HYPOTHESES,"mixture"),
            length(mapping)==1L,mapping %in% c("gear","all"),
            length(conditioning)==1L,conditioning %in% c("prior","survey","posterior"),
            length(target)==1L,target %in% .v1_targets,
            length(estimate)==1L,is.finite(estimate),estimate>0)
  keep <- (hyp=="mixture" | atoms$hyp==hyp) & atoms$mapping==mapping
  w <- atoms[[conditioning]][keep]
  x <- atoms[[target]][keep]
  stopifnot(length(w)>0,all(is.finite(x)),all(x>0),all(w>=0),sum(w)>0)
  w <- w/sum(w)
  abundance <- target %in% .v1_targets[1:3]
  survival <- target=="survival"
  if (survival) stopifnot(all(x<1),estimate<1)
  spread <- if (abundance) v1_chao_sd(ctx) else 0
  vals <- if (abundance) log(x*ctx$bundle$params$n0_2014_free_swimming) else x
  obs <- if (abundance) log(estimate) else estimate
  q <- if (abundance) v1_chao_quantile(ctx,x,w,c(.05,.95)) else v1_quantile(x,w,c(.05,.95))
  error <- v1_crps(vals,w,obs,spread)
  has_ci <- !is.null(lower) || !is.null(upper) || !is.null(level)
  if (has_ci) {
    stopifnot(length(lower)==1L,length(upper)==1L,length(level)==1L,level>0,level<1,
              all(is.finite(c(lower,upper,level))),lower>0,lower<estimate,estimate<upper)
    if (survival) stopifnot(upper<1)
  }
  density <- NA_real_
  se <- NA_real_
  if (abundance || (survival && has_ci)) {
    transform <- if (abundance) log else qlogis
    if (has_ci) se <- diff(transform(c(lower,upper)))/(2*qnorm((1+level)/2))
    width <- sqrt(spread^2+if (has_ci) se^2 else 0)
    mean <- if (abundance) vals else qlogis(vals)
    density <- v1_logsum(log(w)+dnorm(transform(estimate),mean,width,log=TRUE))
    if (survival) density <- density-log(estimate)-log1p(-estimate)
  }
  data.frame(hyp,mapping,conditioning,target,estimate,lo90=q[1],hi90=q[2],
             covered90=estimate>=q[1] && estimate<=q[2],crps=error,
             crps_scale=if (abundance) "log_abundance" else "natural",
             log_density=density,measurement_sd=se,
             density_scale=if (abundance) "log_abundance" else if (survival) "survival" else NA_character_,
             pr_decline=if (startsWith(target,"lambda_")) sum(w[x<1]) else NA_real_)
}
