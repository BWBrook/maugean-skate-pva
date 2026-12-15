#!/usr/bin/env Rscript
# Exploratory decompositions after the Stage B lock. Use the compact record
# only. This script neither updates the prediction archive nor reads CKMR.
source("scripts/v1_setup.R")
folder <- "docs/evidence"
root <- file.path(folder,"v1-diagnostics")
dir.create(root,showWarnings=FALSE)
get_data <- function(dir, file) read.csv(file.path(folder,dir,paste0(file,".csv")))
save_table <- function(d,name) write.csv(d,file.path(root,paste0(name,".csv")),row.names=FALSE)
ctx <- v1_context()
ev <- get_data("v1-hindcast","evidence")
a <- get_data("ckmr-freeze","state-probabilities")
b <- subset(a,mapping=="all")
pred <- get_data("ckmr-freeze","predictions")
stopifnot(nrow(a)==2160L,nrow(b)==1080L,nrow(pred)==288L)
sets <- c(split(b,b$hyp),list(mixture=b))
weights <- c("prior","survey","posterior")
bind <- function(keys,fn) do.call(rbind,lapply(keys,fn))

# Does the sign of the endpoint trend change within a productivity setting?
background <- bind(names(sets),function(h) {
  s <- sets[[h]]
  bind(weights,function(k) {
    w <- s[[k]]/sum(s[[k]])
    bind(0:1,function(r) {
      i <- s$replacement==r
      w0 <- w[i]/sum(w[i])
      l <- s$lambda_endpoint[i]
      g <- s$lambda_ols[i]
      data.frame(hyp=h,conditioning=k,replacement=r,mass=sum(w[i]),
                 min_endpoint=min(l),max_endpoint=max(l),
                 p05=v1_quantile(l,w0,.05),median_endpoint=v1_quantile(l,w0,.5),
                 p95=v1_quantile(l,w0,.95),pr_below_095=sum(w0[l<.95]),
                 pr_decline=sum(w0[l<1]),pr_ols_decline=sum(w0[g<1]),
                 decline_mass=sum(w[i & s$lambda_endpoint<1]))
    })
  })
})
for (h in names(sets)) for (k in weights) {
  z <- subset(background,hyp==h & conditioning==k)
  v <- subset(pred,hyp==h & conditioning==k & mapping=="all")
  stopifnot(abs(sum(z$mass)-1)<1e-10,
            abs(sum(z$decline_mass)-v$pr_decline[v$target=="lambda_endpoint"])<1e-10,
            abs(sum(z$mass*z$pr_ols_decline)-v$pr_decline[v$target=="lambda_ols"])<1e-10)
}
save_table(background,"background")

# On the primary log scale, anchor variance adds exactly to the discrete
# variance. Never mix the two incompatible inclusion assumptions.
scale_parts <- bind(c("all","gear"),function(key) {
  s <- subset(a,mapping==key)
  bind(weights,function(k) {
    w <- s[[k]]/sum(s[[k]])
    bind(.v1_targets[1:3],function(t) {
      x <- log(s[[t]])
      structural <- sum(w*(x-sum(w*x))^2)
      anchor <- v1_chao_sd(ctx)^2
      data.frame(mapping=key,conditioning=k,target=t,anchor_var=anchor,
                 state_var=structural,anchor_share=anchor/(structural+anchor))
    })
  })
})
save_table(scale_parts,"log-abundance-variance")

# T = tag likelihood, S = survey likelihood. Within HA and HX, integrate
# over the *same* model-specific grid in the three comparisons.
# Shared event   E[S(e,w) T(e,w)]
# Separate draws E[S(e,w)] E[T(e,w)]
# Tags only      E[S(0,w)] E[T(e,w)]
# S integrated at e=0 is obtained by conditioning the survey masses on
# zero and dividing by their prior mass at zero. Calendar and productivity
# are independent of the event prior. The zero-event survey is constant
# across event windows. The separate and tags-only comparators are new.
tags <- read.csv("data/telemetry-2019-individuals.csv")
settings <- data.frame(branch=c("primary","exits_survive","exits_die","tag_survival_0.65","tag_survival_0.75"),
                       fate=c("right_censored_km","exits_survive","exits_die",rep("right_censored_km",2)),
                       base=c(rep(ctx$bundle$params$v1_tag_annual_survival,3),
                              v1_limits(ctx,"v1_tag_annual_survival")))
transfer <- bind(c("HA","HX"),function(h) {
  s <- sets[[h]]
  p <- s$prior/sum(s$prior)
  q <- s$survey/sum(s$survey)
  no_event <- sum(q[s$excess==0])/sum(p[s$excess==0])
  el <- function(name) ev$log_ev[ev$hyp==h & ev$branch==name]
  if (h=="HA") stopifnot(abs(log(no_event)+el("survey_only")-
    ev$log_ev[ev$hyp=="H0" & ev$branch=="survey_only"])<1e-9)
  bind(seq_len(nrow(settings)),function(i) {
    z <- settings[i,]
    t <- v1_telemetry_counts(tags,z$fate)
    key <- unique(s[c("excess","window")])
    tag_like <- vapply(seq_len(nrow(key)),function(j) {
      ls <- log(v1_tag_survival(ctx,key$excess[j],key$window[j],z$base))/.v1_days
      exp(sum(ls*t$alive_days + log(-expm1(ls))*t$failures))
    },numeric(1))
    tag <- tag_like[match(paste(s$excess,s$window),paste(key$excess,key$window))]
    tag_log <- log(sum(p*tag))
    shared <- sum(q*tag)/sum(p*tag)
    stopifnot(abs(log(shared)-(el(z$branch)-el("survey_only")-tag_log))<1e-9)
    if (z$branch=="primary") {
      stopifnot(abs(tag_log-el("tags_only"))<1e-9,
                max(abs(q*tag/sum(q*tag)-s$posterior/sum(s$posterior)))<1e-9)
    }
    data.frame(hyp=h,branch=z$branch,shared_over_independent=shared,
               shared_over_tags_only=shared/no_event,
               independent_over_tags_only=1/no_event)
  })
})
save_table(transfer,"event-transfer")
print(subset(transfer,branch=="primary"),row.names=FALSE,digits=4)
print(subset(background,conditioning=="posterior" & hyp %in% c("HA","HX","mixture")),
      row.names=FALSE,digits=4)

# Conversion sensitivity, including a direct check that the forcing really
# changes. The first oxygen perturbation is late in the analysis interval.
observed <- ctx$forcing
conversion <- bind(c("conversion_low","conversion_high"),function(name) {
  s <- v1_stress_context(ctx,v1_stresses(ctx)[[name]])
  shift <- s$forcing$do_pct-observed$do_pct
  dir <- if (name=="conversion_low") -1 else 1
  stopifnot(max(abs(shift-dir*observed$do_conv_se))<1e-10)
  old <- v1_project(ctx,egg_half=35,excess=.34,trace=TRUE)
  new <- v1_project(s,egg_half=35,excess=.34,trace=TRUE)
  unequal <- function(x,y) which(abs(x-y)>1e-12)[1L]
  census <- function(x) x$annual[,"mature"]
  stopifnot(max(abs(census(old)-census(new)))<1e-12,
            max(abs(new$history[,"hatched"]-old$history[,"hatched"]))>1e-8,
            abs(v1_demographic_targets(old,"all")["survival"]-
                  v1_demographic_targets(new,"all")["survival"])<1e-12)
  first <- unequal(new$history[,"hatched"],old$history[,"hatched"])
  bind(.V1_ZONES,function(z) bind(.V1_STRATA,function(k) {
    u <- shift[,z,k]
    active <- which(u!=0)
    data.frame(case=name,zone=z,depth=k,n=length(active),n_visits=sum(ctx$t_visit %in% active),
               min_shift=min(u),max_shift=max(u),
               from=if (length(active)) format(min(observed$dates[active]),"%Y-%m") else "",
               to=if (length(active)) format(max(observed$dates[active]),"%Y-%m") else "",
               first_hatch_shift_all_zones=format(observed$dates[first],"%Y-%m"))
  }))
})
save_table(conversion,"oxygen-conversion")

# Additional length diagnostics. The run that generated these predictions
# fixes the six-survey weights and reads no observed frequency bars.
if (file.exists("outputs/v1_lengths/length-expectations.csv")) {
  z <- read.csv("outputs/v1_lengths/length-expectations.csv")
  stopifnot(nrow(z)==2880L,!anyNA(z),!anyDuplicated(z[1:5]),
            all(z$minimum<=z$average+1e-10 & z$average<=z$maximum+1e-10),
            all(z$minimum>=0 & z$maximum<1+1e-10))
  by <- split(z,interaction(z$hyp,z$year,z$sex,z$cv))
  stopifnot(all(vapply(by,function(d) all(diff(d$average)>= -1e-10),logical(1))))
  post <- subset(ev,branch=="primary")
  z$weighted <- z$average*post$post[match(z$hyp,post$hyp)]
  rr <- aggregate(weighted~year+sex+cv+cut_mm,subset(z,hyp!="mixture"),sum)
  check <- merge(rr,subset(z,hyp=="mixture"),by=c("year","sex","cv","cut_mm"))
  stopifnot(nrow(check)==360L,max(abs(check$weighted.x-check$average))<1e-10)
  save_table(z[setdiff(names(z),"weighted")],"length-expectations")
}
bins <- read.csv("data/historical-length-bins.csv")
support <- bind(c("F","M"),function(key) {
  upper <- max(ctx$tl[ctx$sex==key])
  bind(.V1_YEARS,function(y) {
    z <- subset(bins,year==y & sex==key)
    data.frame(year=y,sex=key,sex_sample=sum(z$count),max_length=upper,
               unplaced=sum(z$count[is.na(z$bin_centre_mm)]),
               beyond_max=sum(z$count[z$bin_centre_mm-5>upper],na.rm=TRUE),
               beyond_max_10mm=sum(z$count[z$bin_centre_mm-10>upper],na.rm=TRUE))
  })
})
save_table(support,"upper-length-support")

# All years report winter and spring. Reweight the SAME two published
# seasonal means in every year. This is a description of the known catches,
# with no new likelihood or claim of controlled effort within a season.
season <- read.csv("data/historical-seasonal-cpue.csv")
eff <- read.csv("data/historical-survey-effort.csv")
obs <- read.csv("data/historical-observations.csv")
stopifnot(nrow(season)==19L,!anyDuplicated(season[1:2]),all(season$mean_net_hour>0),
          identical(eff$year,obs$year),sum(eff$cpue_deployments)==2167,
          sum(eff$all_deployments_app1)==2235,identical(obs$net_deployments,eff$cpue_deployments))
common <- Reduce(intersect,split(season$season,season$year))
stopifnot(setequal(common,c("Winter","Spring")))
rate <- function(k) {
  s <- subset(season,season==k)
  s$mean_net_hour[match(eff$year,s$year)]
}
ws <- data.frame(year=eff$year,winter=rate("Winter"),spring=rate("Spring"),
                 per_net=obs$cpue_catches/eff$cpue_deployments,
                 per_net_hour=obs$cpue_catches/(eff$cpue_deployments*eff$mean_soak_hours),
                 published=obs$cpue_mean)
ws$equal_season <- (ws$winter+ws$spring)/2
stopifnot(!anyNA(ws))
save_table(ws,"seasonal-rates")
z <- combn(nrow(ws),2)
pairs <- bind(seq_len(ncol(z)),function(i) {
  x <- ws[z[1,i],]
  y <- ws[z[2,i],]
  dw <- y$winter-x$winter
  ds <- y$spring-x$spring
  threshold <- if (dw*ds<=0 && ds!=dw) -dw/(ds-dw) else NA_real_
  ratio <- function(w)
    ((1-w)*y$winter+w*y$spring)/((1-w)*x$winter+w*x$spring)
  if (is.finite(threshold)) stopifnot(abs(ratio(threshold)-1)<1e-12)
  bounds <- range(ratio(0:1))
  stopifnot(all(ratio(seq(0,1,.01))>=bounds[1]-1e-12 &
                  ratio(seq(0,1,.01))<=bounds[2]+1e-12))
  data.frame(from=x$year,to=y$year,ratio_per_net=y$per_net/x$per_net,
             ratio_per_net_hour=y$per_net_hour/x$per_net_hour,
             ratio_published=y$published/x$published,
             ratio_equal_weight=ratio(.5),ratio_winter=ratio(0),
             ratio_spring=ratio(1),ratio_min=bounds[1],ratio_max=bounds[2],
             spring_share_at_parity=threshold)
})
# Only the reported rounded mean soaks enter this annual summary.
scale <- eff$mean_soak_hours
power_ratio <- scale[match(pairs$from,eff$year)]/scale[match(pairs$to,eff$year)]
pairs$soak_exponent_at_parity <- NA_real_
ok <- (pairs$ratio_per_net-1)*(pairs$ratio_per_net_hour-1)<=0 & power_ratio!=1
pairs$soak_exponent_at_parity[ok] <- -log(pairs$ratio_per_net[ok])/log(power_ratio[ok])
stopifnot(max(abs(pairs$ratio_per_net*power_ratio-pairs$ratio_per_net_hour))<1e-10)
save_table(pairs,"seasonal-ratios")
print(subset(pairs,from %in% c(2014,2022) & to>=2023),digits=4,row.names=FALSE)

# The fitted size term sees only the combined count below 600 mm. For a
# separate diagnostic, hold this count and both sex totals fixed. Enumerate
# every attainable (class total, below-cut count) in each sex. Unplaced
# bars can have any length. The intervals are closed on the left.
within_bounds <- function(y,s,cut,width=5) {
  z <- bins[bins$year==y & bins$sex==s,]
  centre <- rep(z$bin_centre_mm,z$count)
  low <- ifelse(is.na(centre),0,centre-width)
  high <- ifelse(is.na(centre),Inf,centre+width)
  base <- length(centre)+1L
  if (cut<600) {
    possible <- cbind(high>600,low<600 & high>cut,low<cut)
  } else {
    possible <- cbind(low<600,high>cut,low<cut & high>600)
  }
  # Codes 0, base, base+1 respectively mean outside class, inside but
  # above the cut, and inside below the cut. Integer codes are one-to-one.
  codes <- 0L
  for (j in seq_along(centre)) {
    keys <- c(0L,base,base+1L)[possible[j,]]
    codes <- unique(as.vector(outer(codes,keys,"+")))
  }
  m <- codes%/%base
  x <- codes%%base
  # All integers between the bounds for the other sex are attainable.
  other <- bins[bins$year==y & bins$sex!=s,]
  u <- rep(other$bin_centre_mm,other$count)
  bounds <- c(sum(u+width<=600,na.rm=TRUE),sum(is.na(u) | u-width<600))
  i <- match(y,obs$year)
  total <- obs$juveniles_lt600mm_n[i]
  stopifnot(length(centre)+length(u)==obs$length_sample_n[i])
  needed <- total-if (cut<600) m else length(centre)-m
  ok <- needed>=bounds[1] & needed<=bounds[2]
  stopifnot(any(ok),all(x<=m),!anyNA(ok))
  frac <- x[ok & m>0]/m[ok & m>0]
  data.frame(year=y,sex=s,cut_mm=cut,bin_halfwidth=width,
             n_min=min(m[ok]),n_max=max(m[ok]),
             below_min=min(x[ok]),below_max=max(x[ok]),
             prop_min=if(length(frac)) min(frac) else NA_real_,
             prop_max=if(length(frac)) max(frac) else NA_real_)
}
cuts <- setdiff(seq(400,850,by=50),600)
attainable <- bind(c(5,10),function(h)
  bind(c("F","M"),function(s) bind(obs$year,function(y)
    bind(cuts,function(k) within_bounds(y,s,k,h)))))
save_table(attainable,"within-class-bounds")
if (file.exists("outputs/v1_lengths/within-class.csv")) {
  shape <- read.csv("outputs/v1_lengths/within-class.csv")
  stopifnot(nrow(shape)==2592L,!anyNA(shape),!anyDuplicated(shape[1:5]),
            all(shape$minimum<=shape$average+1e-10 & shape$average<=shape$maximum+1e-10),
            all(shape$minimum>= -1e-10 & shape$maximum<1+1e-10))
  save_table(shape,"within-class")
}
cat("All decompositions complete. No frozen probabilities changed.\n")
