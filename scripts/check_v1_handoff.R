#!/usr/bin/env Rscript
# Standalone audit of the mapping, rounding, calendars and native
# prospective builder. No policy comparison, forecast or refitting.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
v1_lock_check()
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(90542L)
ctx <- v1_context()
cases <- v1_handoff_cases(ctx)
ref <- read.csv("docs/evidence/v1-handoff/design.csv")
stopifnot(isTRUE(all.equal(cases,ref,check.attributes=FALSE)))
expect_error <- function(expr,pattern="") {
  x <- tryCatch({force(expr); NULL},error=conditionMessage)
  stopifnot(is.character(x),grepl(pattern,x,fixed=TRUE))
}
expect_error(v1_history_key("H0",0,3))
expect_error(v1_history_key("HE",0,4))
expect_error(v1_history_key("HJ",0,7,juv_half=Inf))
expect_error(v1_history_key("HM",0,7,excess=.3))
expect_error(v1_history_key("HX",0,7,egg_half=30,pulse=2))
expect_error(v1_history_key("HA",0:1,7))
# This is a fixed-matrix binding constraint, not a barrier to dynamic
# movement through the native destination callback. See V25-06.
Z <- c("A", "B")
P <- matrix(c(0.8, 0.2, 0.1, 0.9), 2, byrow = TRUE,
            dimnames = list(Z, Z))
m <- OpenPVA::pva_model(
  init = OpenPVA::pva_population(sex = "F", age = 1L, patch_id = "A"),
  fields = list(patch_id = "A"), globals = list(P = P), n_steps = 1L
) |>
  OpenPVA::step_dispersal(transition = ~P, field = "patch_id")
expect_error(OpenPVA::compile_scenario(m, n_runs = 1L, seed = 123L),
             "must depend on parameters only")

for (i in c(1L,3L,8L,10L)) {
  h <- v1_handoff_history(ctx,cases[i,])
  x <- h$ctx
  v <- v1_boundary_state(h,"2026-01-01")
  stopifnot(v$index==length(h$dates),v$error<1e-10,
            all(0:6 %in% v$eggs$elapsed_months[v$eggs$mass>0]),
            abs(x$mlt$R0-1)<1e-10 || !h$key$replacement)
  expect_error(v1_handoff_path(h,c(1,3)))
  expect_error(v1_handoff_setup(h,"2025-02-01"))
  expect_error(v1_boundary_state(h,"2026-02-01"))
  expect_error(v1_boundary_state(h,"2025-01-02"))
  expect_error(v1_seasonal_fixture(h,"2026-01-01",401,23),"1 November")
  expect_error(v1_handoff_draw(v,x$schedule,1.5,50))

  # Independently tabulate systematic draws against the joint state.
  n <- 401L
  seed <- .Random.seed
  y <- v1_handoff_draw(v,x$schedule,n,111L+i)
  stopifnot(identical(.Random.seed,seed),
            identical(y,v1_handoff_draw(v,x$schedule,n,111L+i)))
  id <- function(z,keys) do.call(paste,as.list(z[keys]))
  check <- function(obs,cells,keys) {
    counts <- id(cells,keys)
    at <- match(id(obs,keys),counts)
    expected <- n*cells$mass/v$free
    stopifnot(!anyDuplicated(counts),!anyNA(at),all(expected[at]>0),
              max(abs(tabulate(at,length(counts))-expected))<1+1e-9)
    # Integrate over origins. Evaluate the actual integer-count function
    # once per positive-width interval between adjacent discontinuities.
    end <- cumsum(cells$mass)*(n/v$free)
    cut <- sort(unique(c(0,1,ceiling(end)-end)))
    weight <- diff(cut)
    total <- numeric(length(end))
    for (j in which(weight>0))
      total <- total+weight[j]*v1_round_counts(cells$mass,n/v$free,cut[j]+weight[j]/2)
    stopifnot(max(abs(total-expected))<1e-9)
  }
  check(y$population,v$population,c("patch_id","sex","age_months","mature"))
  check(y$capsules,v$eggs,c("patch_id","elapsed_months","depth_stratum"))
  stopifnot(all(is.na(y$capsules$dam_id)),
            all(y$capsules$lay_time== -1L-y$capsules$elapsed_months))

  # Start only the legacy builder on its actual November boundary.
  for (mode in c("benign","O4")) {
    m <- v1_seasonal_fixture(h,"2025-11-01",n,908L+i,mode)
    init <- m$init
    replay <- function() OpenPVA::run_scenario(OpenPVA::compile_scenario(
      m,n_runs=1L,seed=760013L+i))
    fit <- replay()
    c <- fit$census
    caps <- verify_capsule_accounting(fit,init_n_capsules=m$globals$n_capsules)
    stopifnot(nrow(c)==13L,identical(c,replay()$census),all(c$n_bathurst==0),
              all(OpenPVA::summarise_accounting(fit)$reconciled),
              nrow(caps)==12L,all(caps$reconciled),all(c$n_capsules[-1]==caps$after_ovi),
              c$n_alive[1]==n,c$n_capsules[1]==length(m$globals$capsules$elapsed_months),
              c$n_age0[1]==sum(init$age_months<12L),c$n_female[1]==sum(init$sex=="F"),
              c$n_mature_f[1]==sum(init$mature & init$sex=="F"),
              c$n_wha[1]==sum(init$patch_id=="MH_WHA"))
  }
}
cat("Boundary, rounding, dated inputs and eight replicated November starts passed.\n")

# Additional checks after review. Every archived row has to declare all
# biological fields, even if a field is inactive under this mechanism.
archive <- read.csv("docs/evidence/ckmr-freeze/state-probabilities.csv")
keys <- names(formals(v1_history_key))
stopifnot(nrow(archive)==2160L)
for (i in seq_len(nrow(archive))) {
  r <- archive[i,]
  k <- v1_key_from_record(r)
  stopifnot(isTRUE(all.equal(r[keys],k,check.attributes=FALSE)))
}
for (key in keys) {
  expect_error(v1_key_from_record(cases[5,setdiff(names(cases),key)]),"state fields")
  r <- cases[5,]
  names(r)[match(key,names(r))] <- "renamed"
  expect_error(v1_key_from_record(r),"state fields")
}
expect_error(v1_key_from_record(transform(cases[1,],unused_rate=1)),"state fields")
expect_error(v1_key_from_record(cases[1:2,]),"state fields")
expect_error(v1_key_from_record(c(as.list(cases[1,]),list(move=0))),"state fields")

# Propagate previously mature animals explicitly. At each monthly
# birthday mature a fraction of the remaining animals of that sex. Also
# compare the independent November female totals against V1's annual
# mature-female ledger, which is only available for all zones together.
check_mature <- function(h) {
  x <- h$ctx
  m <- x$mat0
  old <- which(x$age < x$n-1L)
  young <- x$age<48L
  birth <- which(x$age>0 & x$age%%12==0L)
  agezero <- which(x$age==0L)
  by_sex <- list(F=x$sex=="F",M=x$sex=="M")
  path <- v1_handoff_path(h,seq_along(h$dates))
  err <- 0
  years <- integer()
  for (i in seq_along(path)) {
    u <- path[[i]]
    rate <- x$surv*u$adult_mult
    rate[,young] <- x$surv[,young]*c(u$juv_surv_th,u$juv_surv_sb,u$juv_surv_wha)
    m[,old+1L] <- t(u$transition)%*%(m[,old]*rate[,old])
    m[,agezero] <- 0
    fish <- h$p$visits[3L*i-2:0,]
    eligible <- fish[,birth]-m[,birth]
    stopifnot(min(eligible)> -1e-10)
    m[,birth] <- m[,birth]+sweep(eligible,2,x$mat_haz[birth],"*")
    counter <- sweep(fish,2,h$mature,"*")
    err <- max(err,abs(m-counter))
    for (s in by_sex)
      err <- max(err,abs(rowSums(m[,s])-rowSums(counter[,s])))
    # Values at the end of October are the 1 November census.
    yr <- x$forcing$year[i]
    if (x$forcing$month[i]==10L && yr %in% 2014:2024) {
      yr_label <- as.character(yr)
      err <- max(err,abs(sum(m[,by_sex$F])-h$p$annual[yr_label,"female"]),
                       abs(sum(m)-h$p$annual[yr_label,"mature"]))
      years <- c(years,yr)
    }
  }
  stopifnot(identical(years,2014:2024),err<1e-10)
  err
}
errors <- vapply(seq_len(nrow(cases)),function(i) {
  h <- v1_handoff_history(ctx,cases[i,])
  if (h$key$hyp %in% c("HA","HX")) {
    dates <- seq(as.Date("2018-11-01"),by="month",length.out=13)
    idx <- match(dates[1:12],h$dates)
    gill <- (1-h$ctx$forcing$gillnet_mort_annual[idx])^(1/12)
    mult <- vapply(v1_handoff_path(h,idx),"[[",numeric(1),"adult_mult")
    dose <- switch(as.character(h$key$window),
        "4"=c(0,0,rep(.25,4),rep(0,6)),
        "7"=c(0,0,rep(1/7,7),rep(0,3)),
        "12"=as.numeric(diff(dates))/365)
    stopifnot(abs(sum(dose)-1)<1e-12,
              max(abs(mult/gill-(1-h$key$excess)^dose))<1e-12)
  }
  check_mature(h)
},numeric(1))
bad <- v1_handoff_history(ctx,cases[8,])
# Swap mature fractions across zones by moving a little recorded female
# mass between two zones within an age. Pooled totals alone do not change.
j <- which(bad$ctx$sex=="F" & bad$ctx$age==60L)
bad$p$visits[1:2,j] <- bad$p$visits[1:2,j]+c(1,-1)*1e-6
expect_error(check_mature(bad))
cat("Checked all 2160 state rows, event timing and monthly maturity by sex and zone. Max error",
    format(max(errors),digits=3),"\n")
