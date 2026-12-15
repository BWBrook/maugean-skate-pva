#!/usr/bin/env Rscript
# Public validation of the response timing tables, without access to
# private workbooks or original simulation directories.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
source("R/v1_oxygen.R")
source("R/v1_exposure.R")
source("R/v1_timing.R")
source("R/v1_timing_summary.R")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(args) || identical(args,"--export"))
export <- length(args)>0
v1_lock_check()
ctx <- v1_context()
fields <- v1_time_fields(ctx)
keys <- subset(v1_exposure_rows(),hyp %in% c("HJ","HE","HX"))
root <- .v1_time_results
record <- function(name,q=NULL) {
  path <- file.path(root,paste0(name,".csv"))
  if (export && !file.exists(path)) {
    stopifnot(is.data.frame(q))
    write.csv(q,path,row.names=FALSE)
  }
  a <- read.csv(path)
  # A mechanism-specific file contains only NA for the other midpoint.
  for (nm in intersect(names(a),c("egg_half","juv_half")))
    if (is.logical(a[[nm]]) && all(is.na(a[[nm]]))) a[[nm]] <- as.numeric(a[[nm]])
  if (!is.null(q)) {
    stopifnot(identical(names(q),names(a)),identical(dim(q),dim(a)),
              isTRUE(all.equal(q,a,tolerance=1e-9,check.attributes=FALSE)))
  }
  a
}
if (export) {
  dir.create(root,showWarnings=FALSE,recursive=TRUE)
  raw <- read.csv("outputs/v1_timing/timing.csv")
  stopifnot(nrow(raw)==30564L,
    sum(is.finite(raw$agreement))==10188L,max(raw$agreement,na.rm=TRUE)<1e-9,
    max(raw$err)<1e-9,max(abs(5*log(raw$plus/raw$minus)-raw$response))<1e-10)
  raw$season <- ifelse(endsWith(raw$cell,"_warm"),"warm","cool")
  invisible(v1_year_detail(raw))
  blocks <- v1_time_blocks(raw)
}
yearly <- list()
tables <- list()
ref <- v1_time_reference()
common <- function(x) paste(x$component,x$state)
models <- function(x) paste(x$component,x$state,x$panel,x$weight)
for (g in .v1_time_groups) {
  juvenile <- g=="hj"
  cells <- if (juvenile) .v1_hj_units else .v1_egg_units
  q <- record(paste0("endpoints-",g),if (export) blocks[[g]]$endpoints)
  y <- record(paste0("years-",g),if (export) blocks[[g]]$years)
  ids <- match(common(q),common(keys))
  stopifnot(nrow(q)==if (juvenile) 810L else 714L,
            identical(names(q),c(.v1_time_ids,paste0("minus_",cells),paste0("plus_",cells))),
            !anyNA(ids),!anyDuplicated(v1_time_id(q)),
            all(abs(as.matrix(q[paste0("plus_",cells)])-as.matrix(q[paste0("minus_",cells)]))>0))
  cols <- names(keys)[1:8]
  stopifnot(isTRUE(all.equal(q[cols],keys[ids,cols],check.attributes=FALSE)))
  best <- v1_time_best(q,cells)
  stopifnot(isTRUE(all.equal(best,y[names(best)],check.attributes=FALSE,tolerance=1e-9)))
  if (juvenile) {
    stopifnot(all(q$hyp=="HJ"),all(table(q$panel,q$clock,q$weight)==30L),
              all(q$clock %in% .v1_time_clocks),all(q$weight %in% c(.35,.50,.65)))
    # Recheck each stored endpoint against the old forward-only run.
    measured <- q[q$clock=="measured",]
    old <- ref$juvenile
    old$weight <- old$mid_weight
    k <- match(models(measured),models(old))
    stopifnot(length(k)==270L,!anyNA(k))
    for (cell in cells) stopifnot(max(
      abs(measured[[paste0("minus_",cell)]]-old[[paste0("m_",cell)]][k]),
      abs(measured[[paste0("plus_",cell)]]-old[[paste0("p_",cell)]][k]))<1e-9)
  } else {
    stopifnot(all(q$hyp %in% c("HE","HX")),all(q$panel==g),all(q$clock=="measured"),
              all(q$weight %in% c(.15,.50,.85)),all(table(q$weight)==238L))
    d <- q[q$weight==.5,]
    old <- ref$egg[[g]]
    k <- match(common(d),common(old))
    stopifnot(length(k)==238L,!anyNA(k))
    for (j in 1:12) {
      prefix <- paste0(substr(g,1,1),"2")
      stopifnot(max(
        abs(d[[paste0("minus_",cells[j])]]-old[[paste0(prefix,"m",sprintf("%02d",j))]][k]),
        abs(d[[paste0("plus_",cells[j])]]-old[[paste0(prefix,"p",sprintf("%02d",j))]][k]))<1e-9)
    }
  }
  tables[[g]] <- q
  yearly[[g]] <- y
}
years <- do.call(rbind,yearly)
detail <- v1_year_detail(years)
result <- v1_time_comparison(detail)
summary <- record("comparison",result)
doses <- record("blends",v1_time_doses(fields,ctx))
stopifnot(nrow(summary)==2952L,nrow(doses)==810L,
  nrow(years)==5904L,all(doses$n_below>=0 & doses$n_below<=60))

# Check the comparisons in the report with matched histories. The counts
# below describe a finite grid. No assumption about sampling probabilities
# or statistical independence enters the calculation.
j <- subset(summary,hyp=="HJ")
original <- subset(j,clock=="measured")
flat <- subset(j,clock=="flat")
swap <- subset(j,clock=="exchanged")
stopifnot(nrow(original)==270L,identical(models(original),models(flat)),
          identical(models(original),models(swap)),all(original$gap>flat$gap),
          all(flat$gap>0),all(swap$gap<0),
          all(original$max_year_change<original$gap),
          !any(summary$season=="tie"))
eg <- subset(summary,hyp!="HJ")
stopifnot(sum(eg$max_year_change>abs(eg$gap))==69L,
          min(eg$warm_early,eg$cool_early)>.837,
          max(eg$warm_early,eg$cool_early)<.964)
for (h in c("HE","HX")) {
  block <- eg[eg$hyp==h,]
  group <- paste(common(block),block$panel)
  stopifnot(all(table(group,block$weight)==1L))
  changed <- function(value) sum(tapply(value,group,function(x) length(unique(x))>1L))
  checks <- c(changed(block$season),changed(block$leader),
              changed(sub("^[^_]+_([^_]+)_.*$","\\1",block$leader)),
              colSums(table(block$season,block$weight)["cool",,drop=FALSE]))
  target <- if (h=="HE") c(52,56,34,2,47,54) else c(364,460,324,112,416,476)
  stopifnot(all(checks==target))
}
print(with(summary,table(clock,hyp,season)))
print(aggregate(gap~clock,subset(summary,hyp=="HJ"),range),digits=3)
print(aggregate(early~hyp+season,subset(detail,clock=="measured"),range),digits=3)
cat("Verified 30564 pairs, 20376 previously published endpoints and both paths for 5904 maxima.\n")

# Independent path calculation for mixed calendars and egg shares.
# Use the archived population before January 2014. Track dates of
# laying and multiply the seven doses at hatch. No backward propagation,
# annual interpolation, transition matrices or explicit capsule ages.
direct <- function(h,field,weight,cell,delta) {
  u <- h$ctx
  k <- h$key
  p <- u$bundle$params
  dates <- u$forcing$dates
  begin <- match(as.Date("2014-01-01"),dates)
  end <- match(as.Date("2023-12-01"),dates)
  steps <- begin:end
  sex <- c(p$offspring_female_prob,1-p$offspring_female_prob)
  a <- function(i) t(h$p$visits[(3*i-2):(3*i),])
  age <- u$age
  laying <- which(age>0 & age%%12==0 & u$sex=="F")
  eggs <- function(n) colSums((n*h$mature)[laying,,drop=FALSE])*
        p$breeding_prob_baseline*p$wild_eggs_per_mature_female
  n <- a(begin-1L)
  start <- sum(n)
  birth <- matrix(0,nrow=end,ncol=3L)
  for (i in (begin-7L):(begin-1L)) birth[i,] <- eggs(a(i))
  part <- strsplit(cell,"_",fixed=TRUE)[[1]]
  site <- match(part[1],c("TH","SB","WHA"))
  active <- format(dates[steps],"%m") %in% c("11","12","01","02","03","04")
  inc <- delta*if (tail(part,1)=="warm") active else !active
  mid <- u$forcing$do_pct[,,"5-15m"]
  low <- u$forcing$do_pct[,,">15m"]
  mid[steps,] <- field[,1:3]
  low[steps,] <- field[,4:6]
  if (part[2]!="deep") mid[steps,site] <- mid[steps,site]+inc
  if (part[2]!="mid") low[steps,site] <- low[steps,site]+inc
  dest <- u$pi
  gamma <- 1-(1-p$disp_mh_annual/(1-sum(dest^2)))^(1/12)
  juv <- which(age<48L)
  ad <- which(age>=48L)
  surv <- u$surv[1,]
  if (k$hyp!="HJ") {
    h_floor <- p$egg_hatch_surv_hypoxic_floor
    dose <- function(sat) {
      v <- h_floor+(1-h_floor)/(1+exp(-p$do_egg_logistic_slope*(sat-k$egg_half)))
      (p$egg_hatch_surv_benign*v)^(1/7)
    }
    m <- dose(mid)
    d <- dose(low)
  }
  for (i in steps) {
    n <- n*surv*(1-u$forcing$gillnet_mort_annual[i])^(1/12)
    if (k$hyp=="HJ") {
      q <- weight*mid[i,]+(1-weight)*low[i,]
      s <- (.15+.85/(1+exp(-p$do_adult_logistic_slope*(q-k$juv_half))))^(1/12)
      n[juv,] <- sweep(n[juv,],2,s,"*")
      hatch <- birth[i-7,]*p$egg_hatch_surv_benign
    } else {
      w <- if (i-7L<begin) p$egg_depth_deep_share else weight
      when <- (i-6L):i
      hatch <- birth[i-7,]*((1-w)*apply(m[when,],2,prod)+w*apply(d[when,],2,prod))
    }
    if (k$hyp=="HX") {
      yr <- u$forcing$year[i]
      mo <- u$forcing$month[i]
      dose_fraction <- 0
      if (k$window==12L) {
        if (yr==2018L && mo>=11L || yr==2019L && mo<=10L)
          dose_fraction <- as.numeric(dates[i+1L]-dates[i])/365
      } else if (yr==2019L && mo<=k$window) dose_fraction <- 1/k$window
      n[ad,] <- n[ad,]*(1-k$excess)^dose_fraction
    }
    n <- (1-gamma)*n+gamma*outer(rowSums(n),dest)
    n[age>0,] <- n[age<max(age),]
    n[age==0,] <- outer(sex,hatch)
    birth[i,] <- eggs(n)
  }
  1000*sum(n*h$mature)/start
}

# Cross each boundary type, including a flat field and the two exchange
# directions. Each direct calculation uses each layer's actual cohort dose.
cases <- list(
  list(which(keys$hyp=="HE" & keys$egg_half==32.5)[1],"fixed",.15,"measured","WHA_mid_warm"),
  list(which(keys$hyp=="HE" & keys$egg_half==40)[2],"narrow",.85,"measured","TH_deep_cool"),
  list(which(keys$hyp=="HX" & keys$window==7 & keys$excess>.3)[1],"original",.85,"measured","SB_mid_cool"),
  list(nrow(keys),"fixed",.15,"measured","SB_deep_warm"),
  list(which(keys$juv_half==25)[1],"original",.35,"exchanged","WHA_cool"),
  list(which(keys$juv_half==52)[2],"narrow",.5,"flat","SB_warm"),
  list(which(keys$juv_half==37)[1],"fixed",.65,"measured","TH_warm"))
err <- 0
for (spec in cases) {
  k <- keys[spec[[1]],]
  panel <- spec[[2]]
  weight <- spec[[3]]
  clock <- spec[[4]]
  cell <- spec[[5]]
  j <- match(cell,if (k$hyp=="HJ") .v1_hj_units else .v1_egg_units)
  field <- fields[[panel]][[clock]]
  x <- v1_time_state(ctx,k)
  h <- v1_handoff_history(ctx,k)
  f <- v1_time_pair(x,field,weight,j,replay=TRUE)
  table <- tables[[if (k$hyp=="HJ") "hj" else panel]]
  where <- which(common(table)==common(k) & table$panel==panel &
                 table$weight==weight & table$clock==clock)
  stopifnot(length(where)==1L,abs(f["minus"]-table[[paste0("minus_",cell)]][where])<1e-9,
            abs(f["plus"]-table[[paste0("plus_",cell)]][where])<1e-9)
  for (n in c(0,1,5,8,10)) {
    d <- ifelse(seq_len(120L)<=n*12L,2,-2)
    fw <- f["minus"]*exp(sum(f[.v1_fyears[seq_len(n)]])/5)
    rv <- f["plus"]*exp(-sum(f[.v1_ryears[seq_len(n)]])/5)
    err <- max(err,abs(fw-direct(h,field,weight,cell,d)),abs(rv-direct(h,field,weight,cell,-d)))
  }
  if (k$hyp=="HE") {
    # Newly deposited eggs cannot change the first seven months of
    # hatches. The first changed hatches are possible in August 2014.
    fish <- seq_len(2*h$ctx$n)
    end <- function(share,n) {
      op <- v1_time_rates(x,field,share,1L,0)
      v1_time_forward(x,op,FALSE,n)[,fish]
    }
    stopifnot(identical(end(.15,7),end(.85,7)),
              max(abs(end(.15,8)-end(.85,8)))>1e-6)
  }
  # A one-month exposure in the WHA immediately before and after
  # each sex-specific cutoff. Include the terminal juvenile dose.
  pulse <- function(i) {
    j <- if (x$warm[i]) 3L else if (k$hyp=="HJ") 6L else 9L
    d <- rep(0,120)
    d[i] <- 2
    value <- function(inc) {
      op <- v1_time_rates(x,field,weight,j,inc)
      m <- v1_time_forward(x,op,FALSE)*x$terminal
      n <- h$ctx$n
      c(sum(m[,1:n]),sum(m[,n+1:n]))
    }
    value(d)-value(-d)
  }
  if (k$hyp=="HJ") {
    stopifnot(all(pulse(120)>0))
  } else {
    stopifnot(all(pulse(72)>0),pulse(73)[1]==0,pulse(84)[2]>0,
              all(pulse(85)==0),all(pulse(120)==0))
  }
}
stopifnot(err<1e-9)
cat("70 cohort projections, 56 direct mixed paths, egg allocation and final maturation checks passed.",
    "Largest cohort discrepancy",format(err,digits=4),"\n")
