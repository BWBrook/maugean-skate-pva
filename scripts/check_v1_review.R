#!/usr/bin/env Rscript
# Independent compact checks of the post-lock results. Base R only.
# No bulk files or external estimates. The reference outputs do not change.
source("scripts/check_v1.R")
v1_lock_check()
table_from <- function(name,folder="v1-diagnostics")
  read.csv(file.path("docs/evidence",folder,paste0(name,".csv")))
check_equal <- function(x,y,eps=1e-9) {
  if (length(x)!=length(y) || anyNA(c(x,y)) || any(abs(x-y)>eps))
    stop("Failed comparison: ",deparse(substitute(x))," and ",deparse(substitute(y)))
}
a <- subset(table_from("state-probabilities","ckmr-freeze"),mapping=="all")
bg <- table_from("background")
stopifnot(nrow(a)==1080L,nrow(bg)==48L,!anyDuplicated(bg[1:3]),
          all(a$lambda_endpoint[a$replacement==1]<1))
for (i in seq_len(nrow(bg))) {
  b <- bg[i,]
  g <- a[a$hyp==b$hyp | b$hyp=="mixture",]
  p <- g[[b$conditioning]]/sum(g[[b$conditioning]])
  take <- g$replacement==b$replacement
  check_equal(b$mass,sum(p[take]))
  check_equal(b$decline_mass,sum(p[take & g$lambda_endpoint<1]))
  check_equal(b$pr_decline,b$decline_mass/b$mass)
  check_equal(b$pr_below_095,sum(p[take & g$lambda_endpoint<.95])/b$mass)
}
check_equal(sum(a$posterior[a$lambda_endpoint>1 & a$lambda_endpoint<=1.02]),.03920749,1e-8)
scale <- table_from("log-abundance-variance")
check_equal(scale$anchor_var/(scale$anchor_var+scale$state_var),scale$anchor_share)
ev <- table_from("evidence","v1-hindcast")
e <- function(key) subset(ev,branch==key)
shared <- subset(table_from("event-transfer"),branch=="primary")
for (h in c("HA","HX")) {
  g <- subset(a,hyp==h)
  ll <- function(b) ev$log_ev[ev$hyp==h & ev$branch==b]
  v <- shared[shared$hyp==h,]
  check_equal(log(v$shared_over_independent),ll("primary")-ll("tags_only")-ll("survey_only"))
  odds0 <- sum(g$survey[g$excess==0])/sum(g$survey)/(sum(g$prior[g$excess==0])/sum(g$prior))
  check_equal(v$shared_over_tags_only,v$shared_over_independent/odds0)
}
for (branch in c("primary","survey_only","tags_only","window_12")) {
  v <- e(branch)
  check_equal(sum(v$post),1)
  p <- sum(v$post[v$hyp %in% c("HA","HX")])
  check_equal(p,c(primary=.97546,survey_only=.26776,tags_only=.97960,window_12=.80438)[branch],1e-5)
}
gr <- table_from("graded")
common <- table_from("common-event")
for (d in list(gr,common)) {
  key <- interaction(d$levels,d$weight,d$dispersion,drop=TRUE)
  for (v in split(d,key)) {
    r <- subset(v,hyp!="mixture")
    j <- subset(v,hyp=="mixture")
    stopifnot(nrow(j)==1L,!anyDuplicated(r$hyp))
    check_equal(sum(r$prior),1)
    for (part in c("train","full")) {
      name <- paste0("log_",part)
      u <- r$prior*exp(r[[name]]-j[[name]])
      check_equal(sum(u),1)
      check_equal(u,if (part=="train") r$train else r$post)
    }
    for (name in c("p_decline","p_below_095","p_k1","p_phi10","mean_hatch"))
      check_equal(j[[name]],sum(r$post*r[[name]]))
    check_equal(v$log_full-v$log_train,v$score_joint)
  }
}
baseline <- subset(gr,levels==2 & dispersion=="original")
scores <- subset(table_from("scores","v1-hindcast"),input=="survey_and_tags")
id <- match(baseline$hyp,scores$model)
check_equal(baseline$score_count,scores$counts[id])
check_equal(baseline$score_joint,scores$joint[id])
dd <- subset(gr,hyp=="mixture" & dispersion=="original" & weight=="equal")
check_equal(dd$p_decline[match(c(2,9,17),dd$levels)],c(.823508,.695252,.686370),1e-6)
stopifnot(all(abs(subset(common,hyp!="mixture")$post-.2)<.06))
be <- table_from("background-evidence")
check_equal(be$counts+be$size_increment+be$tag_increment,be$joint)
check_equal(exp(be$joint),be$odds)
w <- sum(a$posterior[a$replacement==1])
check_equal(w/(1-w),subset(be,stage=="full" & soak=="integrated")$odds)
profile <- table_from("productivity-profile")
stopifnot(nrow(profile)==34L,!anyDuplicated(profile[1:2]))
for (g in split(profile,profile$extended)) {
  check_equal(diff(log(g$hatch)),rep(log(.55/g$hatch[1])/16,16))
  for (column in c("train","post")) check_equal(sum(g[[column]]),1)
}
conv <- table_from("oxygen-conversion")
for (v in split(conv,conv$case)) {
  stopifnot(sum(v$n[v$depth!="0-5m"])==68L,sum(v$n)==102L,
            all(v$first_hatch_shift_all_zones=="2024-08"))
}
st <- table_from("stress/structural","v1-hindcast")
check_equal(range(st$survival[st$hyp %in% c("HA","HX")]),c(.591319,.675597),1e-6)
gof <- table_from("gof/tests","v1-hindcast")
ref <- subset(gof,case=="reference")
check_equal(gof$p,(gof$exceedances+1)/(gof$B+1))
stopifnot(nrow(ref)==7L,all(ref$reject),all(ref$B==4999),!any(ref$near_cutoff))
survey <- table_from("seasonal-rates")
ratio <- table_from("seasonal-ratios")
stopifnot(nrow(ratio)==15L,!anyDuplicated(ratio[1:2]))
one <- survey[match(ratio$from,survey$year),]
two <- survey[match(ratio$to,survey$year),]
check_equal(ratio$ratio_equal_weight,(two$winter+two$spring)/(one$winter+one$spring))
s <- ratio$spring_share_at_parity
ok <- !is.na(s)
check_equal(((1-s)*(two$winter-one$winter)+s*(two$spring-one$spring))[ok],rep(0,sum(ok)))
delta <- ratio$soak_exponent_at_parity
ok <- !is.na(delta)
check_equal((ratio$ratio_per_net^(1-delta)*ratio$ratio_per_net_hour^delta)[ok],rep(1,sum(ok)))
z <- subset(ratio,from==2014 & to==2024)
check_equal(c(z$spring_share_at_parity,z$soak_exponent_at_parity),c(.608696,.692485),1e-6)
# Check within-class expectations against bounds implied by the unconditional
# expectations. A posterior average of ratios need not equal a ratio of means.
cdf <- table_from("length-expectations")
shape <- table_from("within-class")
stopifnot(nrow(cdf)==2880L,nrow(shape)==2592L,!anyDuplicated(cdf[1:5]),
          !anyDuplicated(shape[1:5]))
for (tab in list(cdf,shape)) {
  stopifnot(all(tab$minimum<=tab$average+1e-9 & tab$average<=tab$maximum+1e-9))
  p <- e("primary")
  r <- subset(tab,hyp!="mixture")
  r$weighted <- r$average*p$post[match(r$hyp,p$hyp)]
  avg <- aggregate(weighted~year+sex+cv+cut_mm,r,sum)
  both <- merge(avg,subset(tab,hyp=="mixture"))
  stopifnot(nrow(both)==nrow(avg))
  check_equal(both$weighted,both$average)
}
k <- c("hyp","year","sex","cv")
numerator <- cdf[c(k,"cut_mm","average")]
names(numerator)[6] <- "numer"
denominator <- subset(numerator,cut_mm==600,select=-cut_mm)
names(denominator)[5] <- "denom"
m <- merge(merge(shape,numerator),denominator)
q <- with(m,ifelse(cut_mm<600,numer/denom,(numer-denom)/(1-denom)))
stopifnot(nrow(m)==nrow(shape),all(m$minimum<=q+1e-9 & q<=m$maximum+1e-9))
obs <- table_from("within-class-bounds")
stopifnot(nrow(obs)==216,!anyDuplicated(obs[1:4]),all(is.na(obs$prop_min)==(obs$n_max==0)),
          all(is.na(obs$prop_max)==(obs$n_max==0)))
b <- merge(subset(obs,bin_halfwidth==5),subset(shape,hyp=="mixture" & cv==0))
female <- subset(b,cut_mm==700 & sex=="F")
male <- subset(b,year==2022 & sex=="M" & cut_mm==400)
stopifnot(nrow(female)==6L,all(female$prop_max<female$average),
          sum(female$prop_max<female$minimum)==5L,
          male$n_min==5L,male$n_max==5L,male$below_min==4L,male$below_max==4L)
check_equal(male$average,.00235213,1e-8)
# Reconstruct feasible measured exclusions without using the run's allocation code.
tab <- table_from("allocations")
extra <- subset(tab,case=="figure2")
u <- expand.grid(lapply(extra$raw-extra$filtered,function(n) 0:n))
fits <- rowSums(u)==5 & apply(sweep(as.matrix(u),2,extra$measured-extra$filtered,"-")>=0,1,all)
valid <- as.matrix(u[fits,])
reported <- t(matrix(tab$extra_small[tab$case!="figure2"],nrow=6))
key <- function(m) apply(m,1,paste,collapse="-")
stopifnot(nrow(valid)==4L,setequal(key(valid),key(reported)))
sense <- subset(table_from("filtered-sensitivity"),conditioning=="posterior")
check_equal(sense$p_decline[sense$case=="figure2"],sum(a$posterior[a$lambda_endpoint<1]))
stopifnot(nrow(sense)==5L,max(abs(sense$p_decline-sense$p_decline[1]))<.002)
cat("Compact V1 forecast review checks passed\n")
