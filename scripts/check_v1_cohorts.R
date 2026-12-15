#!/usr/bin/env Rscript
# Independent calculation of November cohorts and survey expectations.
# Read annual rates, dated oxygen and survey designs only. No fitted weights.
source("scripts/v1_setup.R")

# Solve a scalar renewal equation instead of using the monthly Leslie matrix.
# The locked simulation assigns the female stable ages to both sexes initially.
# The optional second initialisation uses male-specific survivorship as well.
cohort_start <- function(x, sex_specific=FALSE) {
  p <- x$bundle$params
  sch <- x$schedule[c("female","male")]
  month <- 0:(12*(nrow(sch$female)-1))
  age <- month %/% 12L + 1L
  n <- length(month)
  annual_steps <- function(s) {
    s$p_surv[age]^(1/12)
  }
  sf <- annual_steps(sch$female)
  sm <- annual_steps(sch$male)
  reach <- function(s) c(1,cumprod(s[-n]))
  laying <- month>0 & month %% 12L==0
  tau <- as.integer(p$egg_incubation_months)
  hatch <- p$egg_hatch_surv_benign
  fp <- p$offspring_female_prob
  eggs <- p$breeding_prob_baseline * p$wild_eggs_per_mature_female
  mat <- unlist(lapply(sch,function(s) s$p_mature[age]),use.names=FALSE)
  reproduction <- reach(sf)*mat[seq_len(n)]*laying*eggs*fp*hatch
  renewal <- function(r) sum(reproduction*exp(-r*(month+tau)))-1
  r <- uniroot(renewal,c(-.1,.1),tol=1e-14)$root
  norm <- sum(reach(sf)*exp(-r*month))
  f <- reach(sf)*exp(-r*month)/norm
  m <- if (sex_specific) reach(sm)*exp(-r*month)/norm else f
  start <- c(f*fp,m*(1-fp))
  total <- sum(start)
  # Initial eggs at elapsed ages 0..tau-1, inferred from the first hatchling class.
  pending <- f[1]*(exp(r)/hatch^(1/tau))^(tau:1)
  pi <- c(p$init_share_tablehead,p$init_share_swanbasin,p$init_share_wha)
  tl <- unlist(lapply(sch,function(s)
    approx(s$age_min*12,s$tl_mm_vbgf,xout=month)$y),use.names=FALSE)
  list(a=outer(start/total,pi),pending=outer(pending/total,pi),
       pi=pi,s=c(sf,sm),rate=exp(12*r),mat=mat,eggs=eggs,
       age=rep(month,2),lengths=tl,tl=round(tl,4),n=n,lay=which(laying))
}

# No queue or maturation hazards. Track each egg cohort by its date of
# deposition. Survivors from a November census are identified at the next
# census by the maturity fraction at their age twelve months earlier.
cohort_check <- function(x, egg_half=NA, juv_half=NA, move=0, excess=0,
                         window_end=4L, pulse=1, availability=c(0,0,0)) {
  p <- x$bundle$params
  fr <- x$forcing
  a0 <- cohort_start(x)
  n <- a0$n
  tau <- nrow(a0$pending)
  months <- fr$n_months
  ok <- function(y,z) {
    stopifnot(length(y)==length(z),identical(as.vector(is.na(y)),as.vector(is.na(z))))
    max(abs(as.numeric(y)-as.numeric(z)),na.rm=TRUE)
  }
  ref <- v1_project(x,egg_half=egg_half,juv_half=juv_half,excess=excess,
                    move=move,pulse=pulse,window_end=window_end,trace=TRUE)
  initial <- max(ok(a0$rate,x$mlt$lambda_annualized),ok(a0$a,t(x$init)),
                 ok(a0$pending,t(x$egg0)))
  # Two legal floating-point evaluations of a half-unit rounding tie at
  # month 182 in the 17-year sensitivity can differ by 0.0001 mm. Check
  # unrounded lengths against the four-place table and require the same bins.
  stopifnot(ok(a0$lengths,x$tl)<5.00001e-5)
  for (cut in c(500,550,600,620))
    stopifnot(all((a0$tl>=cut)==(x$tl>=cut)))
  birth <- matrix(0,months+tau,3)
  birth[seq_len(tau),] <- a0$pending[tau:1,]
  depth <- p$egg_depth_deep_share
  mid <- fr$do_pct[,,"5-15m"]
  deep <- fr$do_pct[, ,">15m"]
  # Prefix sums of log dose on the incubation interval, inclusive at hatch.
  dose <- function(d) {
    floor <- p$egg_hatch_surv_hypoxic_floor
    rel <- if (is.na(egg_half)) d*0+1 else
      floor+(1-floor)/(1+exp(-p$do_egg_logistic_slope*(d-egg_half)))
    z <- rbind(0,apply(log(p$egg_hatch_surv_benign*rel)/tau,2,cumsum))
    exp(z[-1,]-z[pmax(1L,seq_len(months)+1L-tau),])
  }
  factor <- (1-depth)*dose(mid)+depth*dose(deep)
  js <- if (is.na(juv_half)) mid*0+1 else
    (.15+.85/(1+exp(-p$do_adult_logistic_slope*(.65*mid+.35*deep-juv_half))))^(1/12)
  affected <- if (is.null(x$acute_tl)) a0$age>=48 else a0$tl>=x$acute_tl
  gear <- if (is.null(x$gill_tl)) rep(TRUE,2*n) else a0$tl>=x$gill_tl
  disp <- 1-(1-p$disp_mh_annual/(1-sum(a0$pi^2)))^(1/12)
  prev <- c(n,seq_len(n-1),2*n,n+seq_len(n-1))
  adults_at_start <- function(i) {
    # Keep sexes separate on looking back i months.
    if (!i) return(a0$mat)
    v <- numeric(2*n)
    j <- which(a0$age>=i)
    v[j] <- a0$mat[j-i]
    v
  }
  ann <- matrix(NA_real_,11,4)
  survey <- list()
  a <- a0$a
  hist <- matrix(0,months,4)
  sizes <- NULL
  tel <- numeric(12L)
  eff <- x$survey_eff
  visits <- strsplit(eff$survey_months_proxy,";",fixed=TRUE)
  response <- matrix(0,nrow(eff),5)
  sel <- 1/(1+exp(-.025*(a0$tl-560)))
  small <- a0$tl<600
  mean_do <- (mid+deep)/2
  for (i in seq_len(months)) {
    yr <- fr$year[i]
    mo <- fr$month[i]
    if (mo==11 && yr %in% 2014:2024) {
      u <- yr-2013L
      ann[u,1:3] <- c(sum(a),sum(a*a0$mat),sum((a*a0$mat)[seq_len(n),]))
      if (u>1) ann[u-1,4] <- sum(a*adults_at_start(12L))
    }
    j <- (yr-2018)*12 + mo-10
    if (j %in% 1:12) marked <- sum(a*adults_at_start(j-1))
    mortality <- a0$s*(1-fr$gillnet_mort_annual[i])^(gear/12)
    if (window_end==12L) {
      if (j %in% 1:12) {
        days <- as.integer(fr$dates[i+1]-fr$dates[i])
        mortality[affected] <- mortality[affected]*(1-excess)^(days/365)
      }
    } else if (yr==2019 && mo<=window_end) {
      mortality[affected] <- mortality[affected]*(1-excess)^(1/window_end)
    }
    a <- a*mortality
    for (z in 1:3) a[a0$age<48,z] <- a[a0$age<48,z]*js[i,z]
    w <- a0$pi*exp(move*mean_do[i,])
    a <- ((1-disp)*a + disp*outer(rowSums(a),w/sum(w)))[prev,]
    new <- birth[i,]*factor[i,]
    a[c(1L,n+1L),] <- outer(c(p$offspring_female_prob,1-p$offspring_female_prob),
                            new*if (yr %in% 2006:2008) pulse else 1)
    if (j %in% 1:12) tel[j] <- sum(a*adults_at_start(j))/marked
    birth[i+tau,] <- colSums((a*a0$mat)[a0$lay,])*a0$eggs
    hist[i,] <- c(sum(a),sum(a*a0$mat),sum(birth[i+tau,]),sum(new))
    y_index <- match(yr,eff$year)
    if (is.na(y_index) || !mo %in% as.integer(visits[[y_index]])) next
    survey[[length(survey)+1L]] <- t(a)
    if (yr==2014) sizes <- rbind(sizes,c(sum(a),sum(a[a0$tl>=p$v1_gear_cut_mm,])))
    for (z in 1:3) {
      d <- (45-mean_do[i,z])/20
      prob <- sel*exp((availability[1]+small*availability[3])*d+
                        availability[2]*(mo %in% 9:11))
      selected <- a[,z]*prob/length(visits[[y_index]])
      total <- sum(selected)
      response[y_index,] <- response[y_index,]+c(total,sum(selected[small]),sum(selected[1:n]),
                                     total*(z==3),total*(z!=2))
    }
  }
  cfg <- v1_analysis_config(x)
  selected <- v1_select(x,ref,560,cfg,slope=.025)
  s <- v1_survey(x,selected,cfg,availability[1],availability[2],availability[3])
  y <- ann[,2]
  rate <- c(prod(y[-1]/y[-11])^(1/10), exp(coef(lm(log(y)~I(2014:2024)))[2]),
            weighted.mean(ann[1:10,4]/y[1:10],y[1:10]))
  target <- sapply(c(all=1,gear=2),function(u) {
    key <- c("all","gear")[u]
    value <- c(mean(y),prod(y)^(1/11),mean(ann[,3]))/mean(sizes[,u])
    ok(c(value,rate),v1_demographic_targets(ref,key))
  })
  c(initial=initial,census=ok(ann,ref$annual),cohort=ok(tel,ref$tel),
    monthly=ok(hist,ref$history[,1:4]),visit=ok(do.call(rbind,survey),ref$visits),
    survey=max(ok(s$vulnerable,response[,1]),ok(s$juvenile,response[,2]/response[,1]),
               ok(s$female,response[,3]/response[,1]),ok(s$wha,response[,4]/response[,5])),
    targets=max(target))
}

ctx <- v1_context()
cases <- list(H0=list(),HE=list(egg_half=37.5),HJ=list(juv_half=46),
              HA=list(excess=.425),HM=list(move=.3),
              HQ=list(availability=c(-.5,.8,.9)),
              HX=list(egg_half=35,excess=.68,availability=c(0,-.4,0)),
              HX_jul=list(egg_half=40,excess=.51,window_end=7L),
              HX_year=list(egg_half=30,excess=.34,window_end=12L,pulse=2))
audit <- function(x) {
  do.call(rbind,lapply(cases,function(args) do.call(cohort_check,c(list(x=x),args))))
}
out <- rbind(audit(ctx),audit(v1_replacement(ctx)))
stress <- v1_stresses(ctx)
for (name in c("maturity_growth","early_mcy","late_cap","acute_large","gill_selected","egg_deep")) {
  x <- v1_stress_context(ctx,stress[[name]])
  out <- rbind(out,cohort_check(x,egg_half=40,juv_half=42,excess=.4,move=.1))
}
print(signif(apply(out,2,max),3))
stopifnot(nrow(out)==24L,all(is.finite(out)),max(out)<1e-9)
cat(nrow(out),"independent monthly projections verified against the locked process\n")

# Unregistered diagnostic. The initial male age distribution uses the
# female schedule. Quantify the effect of changing that one convention.
male_effect <- function(x) {
  start <- cohort_start(x,TRUE)
  b <- x
  b$init <- t(start$a)
  b$mat0 <- t(start$a*start$mat)
  b$egg0 <- t(start$pending)
  diff <- sapply(cases,function(spec) {
    spec$availability <- NULL
    old <- do.call(v1_project,c(list(ctx=x),spec))
    alt <- do.call(v1_project,c(list(ctx=b),spec))
    annual <- max(abs(alt$annual[,1:3]/old$annual[,1:3]-1))
    sizes <- max(abs(alt$n14/old$n14-1))
    targets <- unlist(lapply(c("all","gear"),function(key) {
      v1_demographic_targets(alt,key)/v1_demographic_targets(old,key)-1
    }))
    c(census=annual,scale=sizes,targets=max(abs(targets)))
  })
  apply(diff,1,max)
}
sex_check <- pmax(male_effect(ctx),male_effect(v1_replacement(ctx)))
cat("Maximum proportional changes with sex-specific initial ages in 18 histories\n")
print(signif(sex_check,4))
