# Design-only diagnostics. An input with no catch or fish fields is enough.
# Call on anonymised sets. Retain row-level results locally.
v1_effort_support <- function(sets,years=sort(unique(sets$year)),time=c("season","month")) {
  time <- match.arg(time)
  fields <- c("set_id","year","month","trip","zone","gear","depth_band",
              "soak_hours","included")
  present <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))
  valid_years <- function(x) is.numeric(x) && all(is.finite(x) & x==floor(x))
  stopifnot(is.data.frame(sets),!anyDuplicated(names(sets)),all(fields %in% names(sets)),
            all(present(sets$set_id)),!anyDuplicated(sets$set_id),
            valid_years(sets$year),valid_years(years),length(years)>1L,!anyDuplicated(years),
            is.logical(sets$included),!anyNA(sets$included))
  q <- sets[sets$included & sets$year %in% years,fields,drop=FALSE]
  stopifnot(setequal(q$year,years),is.numeric(q$month),all(q$month %in% 1:12),
            all(q$zone %in% c("TH","SB","WHA","other","unknown")),
            is.numeric(q$soak_hours),all(is.finite(q$soak_hours) & q$soak_hours>0),
            all(present(q$trip)),all(present(q$gear)),all(present(q$depth_band)))
  q$season <- c("summer","autumn","winter","spring")[(q$month%%12)%/%3+1L]
  strata <- c("zone",time,"gear","depth_band")
  # Unresolved locations count in denominators but cannot define common
  # habitat. Report those sets for reconciliation of the sampling frame.
  core <- q$zone %in% c("TH","SB","WHA")
  stopifnot(any(core))
  # Integer codes avoid collisions between labels that contain a period.
  strata_id <- lapply(q[core,strata,drop=FALSE],function(x) match(x,unique(x)))
  cells <- split(which(core),strata_id,drop=TRUE)
  common <- in_range <- represented <- exact <- rep(FALSE,nrow(q))
  ratio <- rep(NA_real_,nrow(q))
  # Largest across years of the closest duration ratio for a focal set.
  # A missing year leaves the ratio undefined. Reuse of a set is allowed.
  nearest <- function(hours,reference) {
    r <- sort(unique(reference))
    left <- findInterval(hours,r)
    ratio <- function(x) pmax(hours,x)/pmin(hours,x)
    pmin(ratio(r[pmax(1L,left)]),ratio(r[pmin(length(r),left+1L)]))
  }
  variation <- function(x) sum((log(x)-mean(log(x)))^2)
  rows <- vector("list",length(cells))
  for (k in seq_along(cells)) {
    i <- cells[[k]]
    x <- q[i,]
    dur <- x$soak_hours
    byyear <- split(dur,x$year)
    bytrip <- split(dur,list(x$year,match(x$trip,unique(x$trip))),drop=TRUE)
    shared <- length(byyear)==length(years)
    lo <- hi <- NA_real_
    if (shared) {
      lo <- max(vapply(byyear,min,numeric(1)))
      hi <- min(vapply(byyear,max,numeric(1)))
      common[i] <- TRUE
      in_range[i] <- dur>=lo & dur<=hi
      represented[i] <- in_range[i] & setequal(x$year[in_range[i]],years)
      ratio[i] <- Reduce(pmax,lapply(byyear,function(r) nearest(dur,r)))
      exact[i] <- dur %in% Reduce(intersect,byyear)
    }
    rows[[k]] <- data.frame(x[1,strata],years=length(byyear),sets=length(i),
      common=shared,lower=lo,upper=hi,range_overlap=shared && lo<=hi,
      in_range=sum(in_range[i]),represented=sum(represented[i]),exact=sum(exact[i]),
      time_contrasts=sum(vapply(byyear,variation,numeric(1))),
      within_trip=sum(vapply(bytrip,variation,numeric(1))))
  }
  overlap <- do.call(rbind,rows)
  overlap <- overlap[do.call(order,overlap[strata]),]
  rownames(overlap) <- NULL
  stopifnot(all(ratio[common]>=1),all(is.na(ratio[!common])),
            all(!exact | represented),all(!represented | in_range),all(!in_range | common),
            all(overlap$within_trip<=overlap$time_contrasts+1e-10))
  by_year <- do.call(rbind,lapply(sort(years),function(y) {
    keep <- q$year==y
    data.frame(year=y,included=sum(keep),outside_core=sum(keep & !core),
      shared_stratum=sum(keep & common),in_range=sum(keep & in_range),
      represented=sum(keep & represented),exact=sum(keep & exact))
  }))
  per_set <- data.frame(q[c("set_id","year")],core,common,in_range,represented,exact,
                        nearest_ratio=ratio)
  list(by_year=by_year,overlap=overlap,per_set=per_set)
}

# A smaller, duration-only extract can be evaluated independently of
# stratum matching. Include counts of unusable records in every summary.
# No columns containing catches, locations or identifiers are required.
v1_effort_margins <- function(sets) {
  need <- c("year","soak_hours","included")
  stopifnot(is.data.frame(sets),nrow(sets)>0,all(need %in% names(sets)),
            !anyDuplicated(names(sets)),is.numeric(sets$year),all(is.finite(sets$year)),
            all(sets$year==floor(sets$year)),is.numeric(sets$soak_hours),
            is.logical(sets$included),!anyNA(sets$included))
  rows <- function(year) {
    i <- sets$year==year
    use <- list(all=i,included=i & sets$included,excluded=i & !sets$included)
    do.call(rbind,lapply(names(use),function(g) {
      h <- sets$soak_hours[use[[g]]]
      d <- h[is.finite(h) & h>0]
      values <- if (length(d)) {
        c(min(d),mean(d),max(d),sum(d),sum(sqrt(d)),sum(d>=1),sum(d>2),sum(d>5.5),
          sum(pmin(d,93/60)),sum(pmin(d,99/60)),sum(pmin(d,111/60)))
      } else rep(NA_real_,11L)
      names(values) <- c("minimum","mean","maximum","hours","root_hours",
                         "at_least_1h","over_2h","over_5_5h",
                         "capped_93m","capped_99m","capped_111m")
      data.frame(year=year,group=g,sets=length(h),unusable=length(h)-length(d),
                 as.list(values))
    }))
  }
  do.call(rbind,lapply(sort(unique(sets$year)),rows))
}
