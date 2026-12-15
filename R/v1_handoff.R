# Recover the living population and the incubation ledger at a month
# boundary from a primary V1 state. No extra fit or external outcome.
# Source scripts/v1_setup.R first. Separate from the frozen likelihood.
v1_history_key <- function(hyp, replacement, window, egg_half=NA_real_,
                           juv_half=NA_real_, excess=0, move=0, pulse=1) {
  stopifnot(all(lengths(list(hyp,replacement,window,egg_half,juv_half,excess,move,pulse))==1L),
            hyp %in% .V1_HYPOTHESES,
            replacement %in% 0:1,window %in% c(4,7,12),pulse==1,
            if (hyp %in% c("HE","HX")) is.finite(egg_half) else is.na(egg_half),
            if (hyp=="HJ") is.finite(juv_half) else is.na(juv_half),
            excess>=0,excess<1,is.finite(move),move>=0,
            move==0 || hyp=="HM",excess==0 || hyp %in% c("HA","HX"))
  data.frame(hyp=hyp,replacement=replacement,window=window,egg_half=egg_half,
             juv_half=juv_half,excess=excess,move=move,pulse=pulse)
}

# Defaults are useful when constructing a test case. Every stored record
# must state its parameters explicitly, including nulls for inactive rates.
v1_key_from_record <- function(row) {
  fields <- names(formals(v1_history_key))
  meta <- c("case","start","calendar","component","mapping","state",
            "prior","posterior","survey",.v1_targets)
  if (!is.list(row) || is.null(names(row)) || anyDuplicated(names(row)) ||
      !all(fields %in% names(row)) || any(!names(row) %in% c(fields,meta)) ||
      any(lengths(row)!=1L))
    stop("Incomplete, duplicate or unknown biological state fields",call.=FALSE)
  do.call(v1_history_key,as.list(row[fields]))
}

v1_handoff_cases <- function(ctx) {
  hyp <- c("H0","H0","HE","HJ","HA","HA","HA","HM","HX","HX","HE","HJ")
  yr <- c(rep(2018,10),2024,2024)
  window <- c(4,4,4,4,4,7,12,4,7,7,4,4)
  replacement <- as.integer(seq_along(hyp) %in% c(2,10))
  grid <- lapply(unique(hyp),function(h) v1_grid(ctx,h,pulse=FALSE))
  names(grid) <- unique(hyp)
  do.call(rbind,lapply(seq_along(hyp),function(i) {
    h <- hyp[i]
    nearest <- function(n) {
      q <- unique(grid[[h]][[n]])
      ref <- v1_point(ctx,h)[[n]]
      if (is.na(ref)) return(NA_real_)
      q[which.min(abs(q-ref))]
    }
    data.frame(case=sprintf("%02d_%s",i,h),start=sprintf("%d-11-01",yr[i]),
               v1_history_key(h,replacement[i],window[i],nearest("egg_half"),
                              nearest("juv_half"),nearest("excess"),nearest("move")))
  }))
}

# A visit in v1_project is a passive recording of the end-of-month
# numbers at age. Add a row for each patch in every other month, with
# zero weight for the denominator of the original abundance estimate.
v1_handoff_history <- function(ctx, key) {
  z <- v1_key_from_record(key)
  x <- if (z$replacement==1L) v1_replacement(ctx) else ctx
  stopifnot(is.null(x$acute_tl),is.null(x$gill_tl),nrow(z)==1L)
  dates <- x$forcing$dates
  nt <- length(dates)
  augment <- x
  augment$t_visit <- seq_len(nt)
  pos <- as.vector(outer(1:3,3L*(x$t_visit-1L),"+"))
  extra <- data.frame(yi=rep(0L,nt*3),weight=0)
  extra[pos,] <- x$visit[c("yi","weight")]
  augment$visit <- extra
  project <- function(u) v1_project(u,egg_half=z$egg_half,juv_half=z$juv_half,
                       excess=z$excess,move=z$move,window_end=z$window,trace=TRUE)
  p <- project(augment)
  check <- project(x)
  stopifnot(identical(p$n14,check$n14) || max(abs(p$n14-check$n14))<1e-11,
            identical(p$annual,check$annual),identical(p$history,check$history),
            all(p$visits[pos,]==check$visits))
  mature <- unlist(lapply(x$schedule[c("female","male")],
                          function(d) d$p_mature[x$age[seq_len(x$n)]%/%12L+1L]),use.names=FALSE)
  # The maturity transition and subsequent movement operate identically
  # on individuals within each sex, age and zone for these primary states.
  check_total <- function(value,ref) max(abs(rowSums(matrix(value,ncol=3L,byrow=TRUE))-ref))
  delta <- max(check_total(rowSums(p$visits),p$history[,"free"]),
               check_total(as.numeric(p$visits%*%mature),p$history[,"mat"]))
  stopifnot(delta<1e-10)
  list(ctx=x,key=z,p=p,mature=mature,dates=dates,visit_error=delta)
}

# Month-specific conditions. All multipliers are additional to the
# ordinary schedule. The movement matrix here is origin by destination.
v1_handoff_path <- function(history, indices) {
  x <- history$ctx
  z <- history$key
  f <- x$forcing
  p <- x$bundle$params
  stopifnot(length(indices)>0,all(indices %in% seq_along(history$dates)),all(diff(indices)==1L))
  lapply(indices,function(i) {
    d <- history$dates[i]
    sat <- f$do_pct[i,,]
    mid <- sat[,"5-15m"]
    deep <- sat[,">15m"]
    ones <- setNames(rep(1,3),.V1_ZONES)
    egg <- function(q) {
      if (is.na(z$egg_half)) return(ones)
      m <- p$egg_hatch_surv_hypoxic_floor
      setNames((m+(1-m)*plogis((q-z$egg_half)*p$do_egg_logistic_slope))^(1/x$tau),.V1_ZONES)
    }
    # In V1 only HJ imposes this direct juvenile response.
    juvenile <- ones
    if (!is.na(z$juv_half)) {
      q <- .65*mid+.35*deep
      juvenile <- (.15+.85*plogis((q-z$juv_half)*p$do_adult_logistic_slope))^(1/12)
    }
    natural <- (1-f$gillnet_mort_annual[i])^(1/12)
    dose <- 0
    if (z$window==12) {
      if (d>=as.Date("2018-11-01") && d<as.Date("2019-11-01"))
        dose <- as.numeric(seq.Date(d,by="month",length.out=2)[2]-d)/365
    } else if (f$year[i]==2019 && f$month[i]<=z$window) dose <- 1/z$window
    adult <- natural*(1-z$excess)^dose
    dest <- x$pi*exp(z$move*(mid+deep)/2)
    dest <- dest/sum(dest)
    trans <- (1-x$gamma)*diag(3)+x$gamma*matrix(dest,3,3,byrow=TRUE)
    dimnames(trans) <- list(.V1_ZONES,.V1_ZONES)
    stopifnot(all(is.finite(trans)),max(abs(rowSums(trans)-1))<1e-12)
    list(egg_surv_month_shallow=egg(mid),egg_surv_month_deep=egg(deep),
         juv_surv_th=unname(natural*juvenile[1]),juv_surv_sb=unname(natural*juvenile[2]),
         juv_surv_wha=unname(natural*juvenile[3]),adult_mult=unname(adult),transition=trans)
  })
}

v1_boundary_state <- function(history, date) {
  date <- as.Date(date)
  x <- history$ctx
  f <- history$p
  p <- x$bundle$params
  # End of t is start of t+1. The oldest cohort is one month from hatch.
  i <- match(date,seq(history$dates[1],by="month",length.out=length(history$dates)+1L))-1L
  stopifnot(length(i)==1L,!is.na(i),i>=x$tau)
  at <- function(t) f$visits[(3L*t-2L):(3L*t),,drop=FALSE]
  a <- at(i)
  m <- sweep(a,2,history$mature,"*")
  eggs <- expand.grid(patch_id=.V1_ZONES,elapsed_months=0:(x$tau-1L),
                      depth_stratum=c("0-15m",">15m"),stringsAsFactors=FALSE)
  eggs$mass <- NA_real_
  share <- p$egg_depth_deep_share
  path <- v1_handoff_path(history,seq.int(i-x$tau+1L,i))
  month <- p$egg_hatch_surv_benign^(1/x$tau)
  for (e in 0:(x$tau-1L)) {
    laid <- as.numeric(at(i-e)[,x$birth,drop=FALSE]%*%history$mature[x$birth])*
      p$wild_eggs_per_mature_female*p$breeding_prob_baseline
    stopifnot(abs(sum(laid)-f$history[i-e,"laid"])<1e-10)
    d <- laid*share
    s <- laid*(1-share)
    for (j in seq_len(e)) {
      u <- path[[x$tau-e+j]]
      d <- d*month*u$egg_surv_month_deep
      s <- s*month*u$egg_surv_month_shallow
    }
    eggs$mass[eggs$elapsed_months==e] <- c(s,d)
  }
  fish <- expand.grid(patch_id=.V1_ZONES,age_months=0:(x$n-1L),sex=c("F","M"),
                      mature=c(FALSE,TRUE),stringsAsFactors=FALSE)
  fish$mass <- c(a-m,m)
  err <- max(abs(sum(fish$mass)-f$history[i,"free"]),
             abs(sum(fish$mass[fish$mature])-f$history[i,"mat"]),
             abs(sum(eggs$mass)-f$history[i,"capsules"]))
  stopifnot(err<1e-10,all(eggs$mass>=0),all(fish$mass>=0),sum(fish$mass)>0)
  list(date=date,index=i,free=sum(a),population=fish,eggs=eggs,error=err)
}

# One systematic draw has exact expectation in each cell and total
# within one of the desired size. Separate starts for fish and eggs.
v1_round_counts <- function(mass,scale,u) {
  as.integer(diff(floor(c(0,cumsum(mass)*scale)+u)))
}

v1_handoff_draw <- function(state,schedule,n,seed) {
  stopifnot(length(n)==1L,is.finite(n),n>0,n==as.integer(n),
            length(seed)==1L,is.finite(seed),seed>=0,seed==as.integer(seed),
            all(state$population$mass>=0),all(state$eggs$mass>=0),
            isTRUE(all.equal(sum(state$population$mass),state$free,tolerance=1e-12)))
  sample_cells <- function(cells) {
    u <- runif(1)
    size <- v1_round_counts(cells$mass,n/state$free,u)
    cells[rep(seq_along(size),size),,drop=FALSE]
  }
  picked <- .with_isolated_rng(seed,{list(sample_cells(state$population),sample_cells(state$eggs))})
  d <- picked[[1]]
  e <- picked[[2]]
  stopifnot(nrow(d)==n,abs(nrow(e)-sum(state$eggs$mass)*n/state$free)<1+1e-8)
  # Put the originally mature animals first. OpenPVA IDs are permanent
  # and newly hatched animals cannot acquire an earlier cohort's IDs.
  d <- d[order(!d$mature),]
  pop <- OpenPVA::pva_population(sex=d$sex,age=as.integer(d$age_months%/%12L),
     age_months=as.integer(d$age_months),tl_mm=.compute_monthly_tl_vec(d$sex,d$age_months,schedule),
     patch_id=d$patch_id,mature=d$mature,
     released_new=rep(FALSE,n),wildborn=rep(TRUE,n))
  stopifnot(all((pop$id<=sum(pop$mature))==pop$mature))
  # Parentage of already deposited eggs is unknown. No pedigree inference.
  caps <- list(dam_id=rep(NA_integer_,nrow(e)),patch_id=e$patch_id,
               depth_stratum=e$depth_stratum,elapsed_months=e$elapsed_months,
               lay_time=as.integer(-1L-e$elapsed_months))
  list(population=pop,capsules=caps)
}

# Observe a population over the recorded months without running a second
# oxygen model. Use the same public OpenPVA steps and capsule, maturation
# and laying processes as the prospective seasonal model.
v1_handoff_model <- function(init, path, schedule) {
  stopifnot(length(path)>0L,is.list(path[[1]]),is.list(init$capsules))
  f <- schedule$female
  g <- schedule$male
  pars <- schedule$params
  # Keep process factories small. The annual rates include the age cap.
  force(path)
  env <- OpenPVA::pva_process(
    name="recorded_exposures",
    run=function(state,context,params) {
      step <- params$steps[[context$time+1L]]
      state$globals[names(step)] <- step
      OpenPVA::pva_result(state)
    },
    params=list(steps=path),writes=paste0("globals.",names(path[[1]])),
    description="Apply only recorded V1 hazards and destination probabilities.",
    role="environment")
  # The high-level transition matrix is fixed at compile time in 2.4.0.
  # The native destination callback can read the current exposure state.
  move <- OpenPVA::dispersal_process(
    destination=function(rows,pop,state,context,params) {
      m <- state$globals$transition
      id <- match(pop$patch_id[rows],rownames(m))
      u <- runif(length(id))
      colnames(m)[1L+(u>=m[id,1])+(u>=m[id,1]+m[id,2])]
    },patches=.V1_ZONES,field="patch_id",name="monthly_dispersal",
    requires="globals.transition")
  advance <- .make_monthly_age_mature_process(schedule)
  hatch <- .make_capsule_hatch_process()
  ovi <- .make_oviposition_process()
  shared <- list(incubation_months=init$tau,H=pars$H,female_prob=pars$female_prob,
                 tl_0_f=f$tl_mm_vbgf[1],tl_0_m=g$tl_mm_vbgf[1])
  hatch$params <- c(shared,list(debug_drop_n=0L,debug_drop_time=-1L))
  ovi$params <- c(shared,list(laying_mode="birthday",b=pars$b,E=pars$E,
                              egg_depth_deep_share=init$deep))
  OpenPVA::pva_model(
    name="historical_replay",init=init$population,rates=schedule$rates,
    params=list(initial_adults=sum(init$population$mature)),
    n_steps=length(path),dt=1/12,pedigree=FALSE,initial_census=TRUE,
    fields=list(patch_id="MH_TableHead",age_months=0L,tl_mm=0.0,
                mature=FALSE,released_new=FALSE,wildborn=TRUE),
    globals=c(list(capsules=init$capsules,n_capsules=length(init$capsules$elapsed_months),
                   catastrophe_event=FALSE),path[[1]])) |>
    OpenPVA::step_process(env,uses=character()) |>
    OpenPVA::step_survival(
      name="monthly_survival",
      probability=~rate("p_surv")^(1/12)*ifelse(
        age_months<48L,
        ifelse(patch_id=="MH_TableHead",juv_surv_th,
               ifelse(patch_id=="MH_SwanBasin",juv_surv_sb,juv_surv_wha)),
        adult_mult)) |>
    OpenPVA::step_process(move,uses=character()) |>
    OpenPVA::step_process(advance,uses=character()) |>
    OpenPVA::step_process(hatch,uses=character()) |>
    OpenPVA::step_process(ovi,uses=character()) |>
    OpenPVA::step_census(name="census",metrics=list(
      living=~N,mature_n=~sum(mature),females=~sum(mature & sex=="F"),
      young=~sum(age_months<48L),wha=~sum(patch_id=="MH_WHA"),
      n_capsules=~n_capsules,
      marked=~sum(id<=initial_adults),bathurst=~sum(patch_id=="Bathurst")))
}

v1_handoff_setup <- function(history, date, months=12L) {
  x <- history$ctx
  stopifnot(length(months)==1L,is.finite(months),months>0,months==as.integer(months))
  init <- v1_boundary_state(history,date)
  path <- v1_handoff_path(history,init$index+seq_len(months))
  list(key=history$key,init=init,path=path,schedule=x$schedule,
       deep=x$bundle$params$egg_depth_deep_share,tau=x$tau)
}

v1_handoff_run <- function(setup, n, seed) {
  y <- v1_handoff_draw(setup$init,setup$schedule,n,seed)
  y$tau <- setup$tau
  y$deep <- setup$deep
  model <- v1_handoff_model(y,setup$path,setup$schedule)
  fit <- OpenPVA::run_scenario(OpenPVA::compile_scenario(model,n_runs=1L,seed=seed+1000000L))
  free <- OpenPVA::summarise_accounting(fit)
  eggs <- verify_capsule_accounting(fit,init_n_capsules=length(y$capsules$elapsed_months))
  c <- fit$census
  stopifnot(nrow(eggs)==length(setup$path),all(free$reconciled),all(eggs$reconciled),
            all(c$bathurst==0),nrow(c)==nrow(eggs)+1L,
            c$living[1]==n,c$marked[1]==c$mature_n[1],all(diff(c$marked)<=0),
            all(c$n_capsules[-1]==eggs$after_ovi))
  data.frame(month=0:nrow(eggs),
             c[c("living","mature_n","females","young","wha","n_capsules","marked")],
             laid=c(0,cumsum(eggs$laid)),hatched=c(0,cumsum(eggs$hatched)))
}

# Checkpoints for a single, full November to November replay. An animal
# that was mature at the start had its current age minus one year then.
v1_handoff_reference <- function(history,start,n) {
  start <- as.Date(start)
  stopifnot(format(start,"%m-%d")=="11-01")
  dates <- seq(start,by="month",length.out=13L)
  states <- lapply(dates[c(1,5,8,13)],function(d) v1_boundary_state(history,d))
  x <- history$ctx
  scale <- n/states[[1]]$free
  ans <- do.call(rbind,lapply(states[-1],function(s) {
    f <- s$population
    data.frame(month=s$index-states[[1]]$index,
       living=sum(f$mass),mature_n=sum(f$mass[f$mature]),
       females=sum(f$mass[f$mature & f$sex=="F"]),
       young=sum(f$mass[f$age_months<48L]),wha=sum(f$mass[f$patch_id=="MH_WHA"]),
       n_capsules=sum(s$eggs$mass))
  }))
  windows <- paste0(rep(names(ans)[-1],each=3),"_",ans$month)
  cells <- unlist(ans[-1],use.names=FALSE)
  last <- states[[4]]
  k <- last$index
  age12 <- which(x$age>=12L)
  by_age <- history$p$visits[(k*3L-2L):(k*3L),age12,drop=FALSE]
  marked <- sum(by_age%*%history$mature[age12-12L])
  yr <- format(start,"%Y")
  if (yr %in% 2014:2023)
    stopifnot(abs(marked-history$p$annual[yr,"survivors"])<1e-10)
  q <- history$p$history[(k-11L):k,]
  c(setNames(cells,windows),marked_12=marked,laid_12=sum(q[,"laid"]),
    hatched_12=sum(q[,"hatched"]))*scale
}

v1_handoff_extract <- function(census) {
  take <- census$month %in% c(4,7,12)
  last <- census$month==12
  vars <- c("living","mature_n","females","young","wha","n_capsules")
  s <- unlist(census[take,vars],use.names=FALSE)
  stopifnot(sum(last)==1L,sum(take)==3L)
  c(setNames(s,paste0(rep(vars,each=3),"_",census$month[take])),
    marked_12=census$marked[last],laid_12=census$laid[last],hatched_12=census$hatched[last])
}

# Integration fixture for the original prospective builder. This checks
# transfer of initial state only. O4 here has its own cold start and the
# full V0 oxygen response, independent of the V1 mechanism used to start it.
v1_seasonal_fixture <- function(history,date,n,seed,environment=c("benign","O4")) {
  environment <- match.arg(environment)
  date <- as.Date(date)
  if (length(date)!=1L || is.na(date) || format(date,"%m-%d")!="11-01")
    stop("The V0 seasonal process starts on 1 November. Use dated exposures for other months.")
  x <- history$ctx
  state <- v1_boundary_state(history,date)
  y <- v1_handoff_draw(state,x$schedule,n,seed)
  tape <- if (environment=="O4") generate_exogenous_tapes(
    n_runs=1L,n_steps=12L,dt=1/12,params=x$bundle$params,seed=seed+2000000L)
  model <- build_seasonal_model(x$bundle,schedule=x$schedule,n_years=1L,
     init_pop=y$population,init_capsules=y$capsules,incubation_months=x$tau,
     enable_catastrophe=FALSE,enable_survey=FALSE,env_tape=tape,
     phys_model=if (environment=="O4") "O4" else NULL)
  stopifnot(identical(model$globals$capsules,y$capsules),
            identical(model$init,y$population),
            identical(model$rates$rates,x$schedule$rates),
            model$params$H==x$schedule$params$H)
  model
}
