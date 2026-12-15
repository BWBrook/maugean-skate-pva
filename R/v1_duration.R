# Sensitivity of realised catch ratios to unseen deployment durations.
# Annual arithmetic means are printed to the nearest 0.1 h. Bounds
# include limiting means and durations tending to zero from above.
.v1_duration_root <- "docs/evidence/v1-effort"
.v1_duration_shapes <- c("constant","sqrt","linear","concave")
.v1_duration_cases <- c("split","wide","mean_only")

v1_duration_inputs <- function() {
  a <- read.csv("data/historical-survey-effort.csv")
  b <- read.csv("data/historical-observations.csv")
  stopifnot(identical(a$year,b$year),identical(a$year,c(2014L,2021:2025)),
            identical(a$cpue_deployments,b$net_deployments),
            identical(a$mean_soak_hours,b$mean_soak_hours),
            all(10*a$mean_soak_hours==round(10*a$mean_soak_hours)),
            all(b$cpue_catches>0),all(a$cpue_deployments>0))
  # Counts attributed to specific reasons on p. 10 of Woolley et al.
  # Area restrictions and missing fields may overlap in the source.
  x <- data.frame(year=a$year,all_sets=a$all_deployments_app1,n=a$cpue_deployments,
                  all_catches=b$spatial_catch_total,catches=b$cpue_catches,
                  hours=a$mean_soak_hours,long=c(13L,rep(0L,5L)),
                  metadata=c(1L,1L,4L,2L,0L,0L))
  transform(x,lo=(round(20*hours)-1)/20,hi=(round(20*hours)+1)/20,
            dropped=all_sets-n,net_other=all_sets-n-long-metadata,
            catch_difference=all_catches-catches)
}

# Infimum of opportunity per set divided by opportunity at a common
# reference duration. For the whole class, f(h) = min(h / ref, 1)
# attains the pointwise lower bound and is admissible for both years.
v1_duration_floor <- function(n,mean_hours,limit,ref,shape) {
  stopifnot(n>=1,n==floor(n),mean_hours>0,ref>0,limit>=mean_hours,
            shape %in% .v1_duration_shapes)
  if (shape=="constant") return(1)
  if (shape=="linear") return(mean_hours/ref)
  # Put any remaining time on a single deployment. Ignore empty
  # entries only for continuous curves tending to zero at the origin.
  total <- n*mean_hours
  cap <- min(limit,total)
  k <- min(n,floor(total/cap))
  rem <- max(0,total-k*cap)
  if (rem<1e-12*cap) rem <- 0
  f <- if (shape=="concave") function(h) pmin(h/ref,1) else function(h) sqrt(h/ref)
  (k*f(cap)+f(rem))/n
}

v1_duration_pair <- function(a,b,case,shape) {
  limit <- function(x) switch(case,split=if (x$year==2014) 5.5 else 2,
                                  wide=5.5,mean_only=Inf)
  stopifnot(case %in% .v1_duration_cases,a$hi<=limit(a),b$hi<=limit(b))
  rate <- (b$catches/b$n)/(a$catches/a$n)
  low <- v1_duration_floor(a$n,a$lo,limit(a),b$hi,shape)
  inverse <- v1_duration_floor(b$n,b$lo,limit(b),a$hi,shape)
  data.frame(earlier=a$year,later=b$year,case=case,shape=shape,
             lower=rate*low,upper=rate/inverse)
}

v1_duration_threshold <- function(a,b) {
  # The lower raw rate needs a sufficiently small opportunity per set
  # to catch up to the higher rate. Keep the reported chronological
  # ratio, but orient the threshold towards the year with fewer per set.
  ratio <- (b$catches/b$n)/(a$catches/a$n)
  if (ratio>1) { low <- a; high <- b } else { low <- b; high <- a }
  stopifnot(ratio!=1)
  needed <- (high$n*low$catches)/high$catches
  count <- floor(needed)
  fraction <- needed-count
  total <- low$n*low$lo
  if (total<=needed*high$hi) {
    status <- "equal_possible"
    threshold <- NA_real_
  } else if (count<1) {
    status <- "impossible"
    threshold <- Inf
  } else {
    status <- "requires_spread"
    threshold <- (total-fraction*high$hi)/count
  }
  data.frame(earlier=a$year,later=b$year,per_set=ratio,
             sqrt_of_mean=ratio*sqrt(a$hours/b$hours),
             per_hour=ratio*a$hours/b$hours,
             low_year=low$year,high_year=high$year,
             threshold=threshold,status=status)
}

v1_duration_tables <- function(x=v1_duration_inputs()) {
  ij <- combn(seq_len(nrow(x)),2L,simplify=FALSE)
  cases <- expand.grid(shape=.v1_duration_shapes,case=.v1_duration_cases,
                       stringsAsFactors=FALSE)
  rows <- function(keys,fun) do.call(rbind,lapply(keys,fun))
  bounds <- rows(ij,function(pair) rows(seq_len(nrow(cases)),function(i)
    v1_duration_pair(x[pair[1],],x[pair[2],],cases$case[i],cases$shape[i])))
  contrasts <- rows(ij,function(pair) v1_duration_threshold(x[pair[1],],x[pair[2],]))
  list(margins=x,contrasts=contrasts,bounds=bounds)
}

# Follow-up after seeing the bounds. What could a custodian check
# without releasing any individual durations? The normalized sum of
# capped durations for 2022 strictly above P suffices for a rise.
v1_duration_summary_request <- function(x=v1_duration_inputs()) {
  low <- x[x$year==2022,]
  y <- x[x$year>2022,]
  stopifnot(nrow(low)==1L,all(y$catches/y$n>low$catches/low$n))
  needed <- low$catches*y$n/y$catches
  data.frame(earlier=low$year,later=y$year,cap_minutes=y$hi*60,
    above_equivalent_sets=needed,above_capped_hours=needed*y$hi,
    sufficient_sets_at_cap=floor(needed)+1L,
    sufficient_sets_at_hour=floor(needed*y$hi)+1L)
}

# A second option if anonymous durations can be examined at source.
# For fixed positive duration vectors, every common increasing concave
# response with f(0)=0 is equivalent *on the observed durations* to a
# nonnegative mixture of capped times. The ratio reaches its extrema
# on single caps, at knots in the combined sample. Return aggregates,
# never individual set IDs. Use only where both samples have catches.
v1_duration_known <- function(first,second,catch_first,catch_second) {
  good <- function(z) is.numeric(z) && length(z)>0 && all(is.finite(z) & z>0)
  stopifnot(good(first),good(second),good(catch_first),good(catch_second),
            length(catch_first)==1L,length(catch_second)==1L,
            catch_first==floor(catch_first),catch_second==floor(catch_second))
  knots <- sort(unique(c(first,second)))
  capped <- function(x) {
    z <- sort(x)
    i <- findInterval(knots,z)
    c(0,cumsum(z))[i+1L]+(length(z)-i)*knots
  }
  ratio <- (catch_second/catch_first)*capped(first)/capped(second)
  c(lower=min(ratio),upper=max(ratio),per_set=ratio[1L],per_hour=tail(ratio,1L))
}

# Exploratory extension with positive minima, after the first calculation.
# Subtract a common baseline and apply the original allocation to the
# remaining duration and remaining fraction of the capped response.
v1_duration_interval <- function(n,mean_hours,limit,ref,minimum=0) {
  stopifnot(minimum>=0,minimum<=mean_hours,mean_hours<=limit,ref>0)
  if (minimum>=ref) return(1)
  if (minimum==mean_hours) return(minimum/ref)
  base <- minimum/ref
  base+(1-base)*v1_duration_floor(n,mean_hours-minimum,limit-minimum,
                                    ref-minimum,"concave")
}

v1_duration_minima <- function(x=v1_duration_inputs()) {
  a <- x[x$year==2022,]
  b <- x[x$year>2022,]
  q <- expand.grid(min_minutes=c(0,5,15,30,60),max_hours=c(2,5.5,Inf),later=b$year)
  q$lower <- vapply(seq_len(nrow(q)),function(i) {
    high <- b[b$year==q$later[i],]
    r <- (high$catches/high$n)/(a$catches/a$n)
    r*v1_duration_interval(a$n,a$lo,q$max_hours[i],high$hi,q$min_minutes[i]/60)
  },numeric(1))
  q
}
