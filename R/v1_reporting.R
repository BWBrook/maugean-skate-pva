# Compact tables for the predeclared forecast, score and prediction freeze.
# Preserve the common candidate set, including poorly fitting hypotheses.
v1_parameter_table <- function(run) {
  z <- run$parameters
  wt <- run$design
  z$prior <- z$prior * wt$prior[z$component] / ave(wt$prior,wt$hyp,FUN=sum)[z$component]
  z$posterior <- z$posterior * wt$within[z$component]
  a <- aggregate(cbind(prior,posterior) ~ hyp + parameter + level,z,sum)
  other <- do.call(rbind,lapply(c("calendar","window"),function(nm) {
    u <- data.frame(hyp=wt$hyp,parameter=nm,level=as.character(wt[[nm]]),
                    prior=wt$prior / ave(wt$prior,wt$hyp,FUN=sum),posterior=wt$within)
    aggregate(cbind(prior,posterior) ~ hyp + parameter + level,u,sum)
  }))
  b <- rbind(a,other[other$parameter=="calendar" | other$hyp %in% c("HA","HX"),])
  ss <- aggregate(cbind(prior,posterior) ~ hyp + parameter,b,sum)
  stopifnot(max(abs(ss$prior-1))<1e-9,max(abs(ss$posterior-1))<1e-9)
  b[order(b$hyp,b$parameter),]
}

v1_benchmarks <- function(ctx,s,settings,n=0L) {
  kinds <- c("constant","walk")
  setNames(lapply(seq_along(kinds),function(i) {
    v1_baseline(ctx,s,kinds[i],settings,n=n,seed=785040L+i)
  }),kinds)
}

v1_benchmark_table <- function(benchmarks,test=NULL) {
  do.call(rbind,lapply(benchmarks,function(b) {
    q <- t(apply(b$draws,2,quantile,probs=c(.025,.05,.25,.50,.75,.95,.975),names=FALSE,type=1))
    colnames(q) <- c("p025","p05","p25","p50","p75","p95","p975")
    out <- data.frame(model=b$hyp,year=.V1_YEARS[.V1_TEST],metric="count",q)
    if (!is.null(test)) {
      out$observed <- test$survey$count
      out$covered <- out$observed>=out$p025 & out$observed<=out$p975
    }
    out
  }))
}

# Rebound is evaluated on aggregate filtered counts per nominal net-hour,
# not on abundance or the published season-standardised survey mean.
v1_rebound <- function(ctx,tr,fc,benchmarks,seed=655000L) {
  counts <- setNames(lapply(seq_along(fc),function(i) {
    sims <- v1_future_sim(fc[[i]],seed+i)
    do.call(cbind,lapply(sims,function(x) x[,"count"]))
  }),names(fc))
  counts <- c(counts,lapply(benchmarks,"[[","draws"))
  prev <- tr$survey$count / ctx$exposure[.V1_TRAIN]
  do.call(rbind,lapply(names(counts),function(h) {
    rate <- sweep(counts[[h]],2,ctx$exposure[.V1_TEST],"/")
    back <- rate[,2] >= prev[1]
    sustained <- rowSums(rate>prev[3]) == 3
    data.frame(model=h,n=nrow(rate),above_2022_all=mean(sustained),
               back_to_2014_in_2024=mean(back),both=mean(back & sustained))
  }))
}

v1_scores <- function(t,f) {
  both <- v1_block_scores(t$run,f$run)
  survey <- v1_block_scores(t$run,f$run,FALSE)
  same <- rbind(data.frame(input="survey_and_tags",both),data.frame(input="survey",survey))
  base <- do.call(rbind,lapply(names(t$baselines),function(h) {
    data.frame(input="counts",model=h,
               counts=f$baselines[[h]]$log_ev-t$baselines[[h]]$log_ev,
               size_given_counts=NA_real_,joint=NA_real_)
  }))
  out <- rbind(same,base)
  out$counts_vs_constant <- out$counts - base$counts[base$model=="constant"]
  out$counts_vs_walk <- out$counts - base$counts[base$model=="walk"]
  out
}

# Every entry is a log evidence increment on the identical survey design.
# Branches which include site marks, or only counts, have different outcomes.
# Compare across models within a branch, never across different outcomes.
v1_branch_scores <- function(train,full) {
  x <- merge(v1_aggregate_evidence(train),v1_aggregate_evidence(full),
             by=c("branch","hyp","model_prior"),suffixes=c("_train","_full"))
  stopifnot(!anyNA(x),all(table(x$branch)==7L))
  x$score <- x$log_ev_full - x$log_ev_train
  mix <- v1_group(x,"branch",function(y) {
    tr <- v1_weighted_logmean(y$log_ev_train,y$model_prior)
    fo <- v1_weighted_logmean(y$log_ev_full,y$model_prior)
    data.frame(hyp="mixture",model_prior=1,log_ev_train=tr,post_train=1,
               log_ev_full=fo,post_full=1,score=fo-tr)
  })
  rbind(x,mix)
}

# Separate the fixed observation-law check from the integrated Bayesian
# analysis. Every bootstrap replicate refits its full structural grid and
# constrained rate. 'reject' is the pre-specified p < 0.05 decision and the
# exact binomial interval quantifies bootstrap Monte Carlo uncertainty only.
v1_gof_one <- function(ctx,lib,d,B,seed) {
  x <- v1_bootstrap(ctx,lib,d,B,seed)
  y <- x$fitted
  r <- sum(colSums(x$draws)>=y$stat)
  ci <- binom.test(r,B)$conf.int
  out <- data.frame(hyp=lib$hyp,seed=seed,B=B,nodes=nrow(lib$z),
                    size=lib$cfg$size,phi_j=lib$cfg$phi_j,window=lib$window_end,
                    rate=y$rate,stat=y$stat,exceedances=r,p=x$p,mcse=x$mcse,
                    lower=ci[1],upper=ci[2],reject=x$p<.05,near_cutoff=ci[1]<=.05 && ci[2]>=.05,
                    count_stat=y$components[1],small_stat=y$components[2],tag_stat=y$components[4],
                    count_p=x$p_components[1],small_p=x$p_components[2],
                    tag_p=if (is.null(d$tel)) NA_real_ else x$p_components[4],row.names=NULL)
  list(table=out,parameter=lib$z[y$i,],draws=x$draws)
}

v1_run_gof <- function(ctx,d,workers=1L,small=FALSE) {
  # Six identifiable response families. HM and H0 are exact duplicates
  # for these blocks and are verified before sharing simulated p-values.
  p <- ctx$bundle$params
  s <- v1_settings(ctx)
  k <- p$v1_count_size
  j <- p$v1_length_precision
  design <- data.frame(case=c("reference","diffuse","tight","survey_only","jan_jul","year_round"),
                       k=c(k,min(s$k),max(s$k),k,k,k),
                       phi=c(j,v1_limits(ctx,"v1_length_precision"),j,j,j),window=c(4L,4L,4L,4L,7L,12L))
  ref <- v1_analysis_library(ctx,"H0",small=small)
  hm <- v1_analysis_library(ctx,"HM",small=small)
  v1_assert_neutral(ref,hm)
  jobs <- expand.grid(i=1:6,hyp=setdiff(.V1_HYPOTHESES,"HM"),stringsAsFactors=FALSE)
  jobs <- subset(jobs,i<=4 | hyp %in% c("HA","HX"))
  jobs$seed <- 8410000L+seq_len(nrow(jobs))*10000L
  jobs <- jobs[order(match(jobs$hyp,rev(.V1_HYPOTHESES))),]
  out <- v1_map(seq_len(nrow(jobs)),function(i) {
    a <- jobs[i,]
    z <- design[a$i,]
    cfg <- v1_analysis_config(ctx,count_size=z$k,length_precision=z$phi)
    lib <- v1_prepare_profile(v1_analysis_library(ctx,a$hyp,cfg,z$window,small))
    data <- d
    if (z$case=="survey_only") data$tel <- NULL
    B <- if (small) 4L else if (a$i==1L) 4999L else 1999L
    x <- v1_gof_one(ctx,lib,data,B,a$seed)
    x$table <- data.frame(case=z$case,x$table)
    x$parameter <- data.frame(case=z$case,x$parameter)
    x
  },workers)
  x <- do.call(rbind,lapply(out,"[[","table"))
  # Window sensitivity is only applicable to models with an event.
  alias <- transform(subset(x,hyp=="H0"),hyp="HM",nodes=nrow(hm$z))
  x <- rbind(x,alias)
  x <- x[order(x$case,x$hyp),]
  stopifnot(nrow(x)==32L,all(x$p==(x$exceedances+1)/(x$B+1)))
  list(summary=x,modes=do.call(rbind,lapply(out,"[[","parameter")),
       draws=setNames(lapply(out,"[[","draws"),jobs$seed))
}

# Repeat both the component resampling and count draws on disjoint batches.
# This allows for two levels of simulation noise in forecast diagnostics.
v1_event_precision <- function(ctx,tr,run,benchmarks,n,batches=8L) {
  ans <- lapply(seq_len(batches),function(k) {
    b <- benchmarks
    for (j in seq_along(b)) {
      keep <- seq(k,nrow(b[[j]]$draws),by=batches)
      b[[j]]$draws <- b[[j]]$draws[keep,,drop=FALSE]
    }
    a <- run
    a$pieces <- lapply(run$pieces,function(piece) {
      keep <- seq(k,length(piece$future$k),by=batches)
      list(future=lapply(piece$future,function(x)
        if (is.matrix(x)) x[keep,,drop=FALSE] else x[keep]))
    })
    fc <- v1_forecasts(a,n=n%/%batches,seed=130000L+k*100L)
    v1_rebound(ctx,tr,fc,b,seed=170000L+k*100L)
  })
  v1_group(do.call(rbind,ans),"model",function(x) {
    se <- function(y) sd(y)/sqrt(length(y))
    data.frame(n=sum(x$n),above_2022_all=mean(x$above_2022_all),se_above=se(x$above_2022_all),
               back_to_2014_in_2024=mean(x$back_to_2014_in_2024),se_back=se(x$back_to_2014_in_2024),
               both=mean(x$both),se_both=se(x$both))
  })
}

v1_data_hash <- function(data) {
  file <- tempfile()
  on.exit(unlink(file))
  writeBin(serialize(data,NULL,version=3),file)
  unname(tools::sha256sum(file))
}

# The model file list is explicit, to avoid changing the signature when
# unrelated project code, figures or documentation are added later.
v1_code_stamp <- function(tr) {
  files <- c(paste0("R/",v1_modules,".R"),
             "scripts/v1_setup.R","scripts/run_v1_hindcast.R","scripts/check_v1.R",
             "data/parameter-evidence.csv","data/vital-rates.csv",
             "data/historical-survey-effort.csv","data/historical-forcing-monthly-2011-2025.csv",
             "data/historical-forcing-2005-2025.csv")
  stopifnot(identical(tr$survey$year,.V1_YEARS[.V1_TRAIN]))
  data.frame(input=c(files,"training_object","OpenPVA_functions"),
             sha256=c(unname(tools::sha256sum(files)),v1_data_hash(tr),
                      unname(v1_engine_fingerprint()["sha256"])))
}
