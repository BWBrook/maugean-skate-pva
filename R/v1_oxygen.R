# Diagnostics for the spatial exposure assumptions. These functions
# operate on the frozen inputs and a separate matched-station aggregate.
# No monitoring response, close-kin estimate or intervention weights.
v1_profile_panels <- function(ctx, matched) {
  f <- ctx$forcing
  at <- f$year %in% 2012:2023
  days <- as.Date(matched$date)
  stopifnot(sum(at)==144L,all(f$mhop_tpd[at]==0),all(matched$zone %in% .V1_ZONES),
            all(format(days,"%Y") %in% 2012:2023),!anyNA(matched),
            !anyDuplicated(matched[c("period","band","zone","date")]))
  original <- f$do_pct[at,,2:3]
  dimnames(original)[[1]] <- format(f$dates[at],"%Y-%m")
  sets <- split(matched,paste(matched$period,matched$band,sep="_"))
  panel <- function(x) {
    if (all(x$band!="available")) {
      n <- c(4L,1L,1L)[match(x$zone,.V1_ZONES)]
      stopifnot(all(x$n_mid==n),all(x$n_deep==n))
    }
    date <- as.Date(x$date)
    month <- format(date,"%Y-%m")
    months <- sort(unique(month))
    stopifnot(all(table(month,x$zone)==1),length(unique(date))==length(months))
    order <- order(month,match(x$zone,.V1_ZONES))
    a <- original[months,,,drop=FALSE]
    a[,,1] <- matrix(x$mid_pct[order],ncol=3,byrow=TRUE)
    a[,,2] <- matrix(x$deep_pct[order],ncol=3,byrow=TRUE)
    a
  }
  a <- lapply(sets,panel)
  di <- grep("^day_",names(a),value=TRUE)
  stopifnot(length(a)==7L,length(di)==4L,
     all(vapply(sets[di],function(x)
       identical(sort(unique(x$date)),sort(unique(sets$day_layers$date))),logical(1))))
  c(list(original=original),a)
}

# For zero input and a spatially homogeneous initial inventory, the
# unclipped contrast at 5-15 m is 3/4 of the contrast below 15 m. Clipping
# can break the ratio but cannot reverse the sign between layers.
v1_layer_pairs <- function(a) {
  stopifnot(identical(dimnames(a)[[2]],.V1_ZONES),dim(a)[3]==2L,all(is.finite(a)))
  z <- c("TH","SB","WHA")
  do.call(rbind,lapply(combn(3L,2L,simplify=FALSE),function(ij) {
    d <- a[,ij[1],]-a[,ij[2],]
    clipped <- apply(a[,ij,,drop=FALSE],1,function(x) min(x)<=0 || max(x)>=100)
    data.frame(month=dimnames(a)[[1]],pair=paste(z[ij],collapse="-"),
      mid=d[,1],deep=d[,2],clipped=clipped,residual=d[,1]-.75*d[,2],
      opposite=d[,1]*d[,2]<0,row.names=NULL)
  }))
}

v1_layer_summary <- function(panels) {
  bind <- function(x,fn) do.call(rbind,lapply(x,fn))
  panels$original_day <- panels$original[dimnames(panels$day_layers)[[1]],,]
  panels$original_month <- panels$original[dimnames(panels$month_layers)[[1]],,]
  stopifnot(identical(dimnames(panels$month_layers),dimnames(panels$month_10m_20m)))
  panels$original_month25 <- panels$original[dimnames(panels$month_10m_25m)[[1]],,]
  bind(names(panels),function(name) {
    d <- v1_layer_pairs(panels[[name]])
    bind(c("all",unique(d$pair)),function(pair) {
      a <- if (pair=="all") d else d[d$pair==pair,]
      r <- a$residual[!a$clipped]
      bind(c(0,2,5,10),function(min_pp) {
        keep <- abs(a$mid)>min_pp & abs(a$deep)>min_pp
        opposed <- keep & a$opposite
        data.frame(panel=name,pair=pair,threshold_pp=min_pp,
          periods=length(unique(a$month)),pairs=nrow(a),
          large_pairs=sum(keep),opposed_pairs=sum(opposed),
          periods_opposed=length(unique(a$month[opposed])),
          unclipped=length(r),median_abs_resid=median(abs(r)),
          mean_resid=mean(r),sd_resid=sd(r))
      })
    })
  })
}

# Nearest field satisfying the linear contrast rule, holding each layer's
# arithmetic mean fixed in each month. This is a restricted projection,
# not a fit of the physical model. Bound the values without moving the means.
v1_shared_contrast <- function(a) {
  out <- a
  stopifnot(min(a)>=0,max(a)<=100)
  for (i in seq_len(dim(a)[1])) {
    mid <- a[i,,1]
    deep <- a[i,,2]
    m <- mean(mid)
    d <- mean(deep)
    z <- (.75*(mid-m)+(deep-d))/(1+.75^2)
    lo <- max(-m/.75,-d)
    hi <- min((100-m)/.75,100-d)
    if (min(z)<lo || max(z)>hi) {
      # A single Lagrange multiplier enforces sum(z)==0.
      bounded <- function(b) pmin(hi,pmax(lo,z-b))
      b <- uniroot(function(b) sum(bounded(b)),c(min(z)-hi,max(z)-lo),tol=1e-13)
      z <- bounded(b$root)
    }
    out[i,,1] <- m+.75*z
    out[i,,2] <- d+z
  }
  stopifnot(max(abs(apply(out-a,c(1,3),mean)))<1e-10,
            min(out)>= -1e-10,max(out)<=100+1e-10,
            max(abs(v1_layer_pairs(out)$residual))<1e-10)
  out
}

# Compare biological exposures with all other inputs unchanged. No
# assumed movement during an exposure, no bridging missing months.
v1_layer_dose <- function(a,ctx,share=NULL) {
  p <- ctx$bundle$params
  if (is.null(share)) share <- p$egg_depth_deep_share
  ns <- dim(a)[1]
  key <- dimnames(a)[[1]]
  at <- match(key,format(ctx$forcing$dates,"%Y-%m"))
  stopifnot(length(share)==1L,share>=0,share<=1,
            !anyNA(at),all(diff(at)>0),identical(dimnames(a)[[2]],.V1_ZONES))
  egg <- function(x) {
    v <- do_survival_modifier(x,p$do_egg_half_surv_pct,p$do_egg_logistic_slope,
      floor=p$egg_hatch_surv_hypoxic_floor,dt=1/12,ref_duration_yr=ctx$tau/12)
    matrix(v,nrow=ns)
  }
  shallow <- egg(a[,,1])
  deep <- egg(a[,,2])
  juv <- matrix(do_survival_modifier(.65*a[,,1]+.35*a[,,2],p$v1_juv_half_pct,
             p$do_adult_logistic_slope,floor=.15,dt=1/12,ref_duration_yr=1),nrow=ns)
  windows <- function(duration,metric) {
    start <- seq_len(ns-duration+1L)
    start <- start[at[start+duration-1L]-at[start]==duration-1L]
    if (!length(start)) return(NULL)
    intervals <- outer(start,0:(duration-1L),"+")
    prod_m <- function(values) {
      out <- matrix(1,nrow=length(start),ncol=3L)
      for (j in seq_len(duration)) out <- out*values[intervals[,j],,drop=FALSE]
      out
    }
    v <- if (metric=="hatch")
      p$egg_hatch_surv_benign*((1-share)*prod_m(shallow)+share*prod_m(deep)) else prod_m(juv)
    stopifnot(all(v>=0 & v<=1))
    data.frame(metric=metric,first=rep(key[start],3),last=rep(key[start+duration-1L],3),
      zone=rep(.V1_ZONES,each=length(start)),value=as.vector(v))
  }
  rbind(windows(ctx$tau,"hatch"),windows(12L,"juvenile_modifier"))
}

v1_dose_differences <- function(panels,ctx) {
  # Report exposure contrasts at the default and both endpoints of the
  # plausible deep fraction. Juvenile calculations do not use egg depth.
  p <- ctx$bundle$params
  primary <- panels$original
  a <- c(list(shared=v1_shared_contrast(primary)),panels[grep("^month_",names(panels))])
  shares <- c(p$egg_depth_deep_share,v1_limits(ctx,"egg_depth_deep_share"))
  stopifnot(!anyDuplicated(shares))
  results <- lapply(shares,function(share) {
    base <- v1_layer_dose(primary,ctx,share)
    do.call(rbind,lapply(names(a),function(name) {
      alt <- v1_layer_dose(a[[name]],ctx,share)
      if (share!=shares[1]) alt <- alt[alt$metric=="hatch",]
      k <- c("metric","first","last","zone")
      x <- merge(base,alt,by=k,suffixes=c("_original","_alternative"))
      stopifnot(nrow(x)==nrow(alt),!anyDuplicated(x[k]))
      data.frame(panel=name,deep_share=ifelse(x$metric=="hatch",share,NA_real_),
                 x,delta=x$value_alternative-x$value_original)
    }))
  })
  out <- do.call(rbind,results)
  rownames(out) <- NULL
  out
}

v1_dose_summary <- function(d) {
  g <- c("panel","metric","deep_share","zone")
  both <- rbind(d,transform(d,zone="all"))
  split_id <- do.call(paste,both[g])
  stats <- function(x) {
    z <- x$delta
    data.frame(x[1,g],n=nrow(x),n_periods=length(unique(x$first)),
       original=mean(x$value_original),alternative=mean(x$value_alternative),
       mean_diff=mean(z),mean_abs=mean(abs(z)),median_abs=median(abs(z)),
       p95_abs=unname(quantile(abs(z),.95)),max_abs=max(abs(z)),over_2pp=sum(abs(z)>.02))
  }
  r <- do.call(rbind,lapply(split(both,split_id),stats))
  rownames(r) <- NULL
  r
}

# Exercise all four implementations on the same tape, beginning in
# November. This is a structural test with synthetic conditions only.
v1_synthetic_oxygen <- function(ctx) {
  p <- ctx$bundle$params
  k <- 144L
  t <- generate_exogenous_tapes(1L,k,dt=1/12,params=p,seed=187401L)
  fields <- c("z_basin","z_inflow","river_flow_m3s","halocline_m","temp_c","u_outage")
  run <- function(id) {
    a <- array(0,c(k,3,2),list(seq_len(k),.V1_ZONES,.V1_STRATA[2:3]))
    state <- list()
    err <- numeric(k)
    for (i in seq_len(k)) {
      step <- lapply(t[fields],function(x) x[1L,i])
      z <- simulate_harbour_oxygen(step,state,id,params=p,dt=1/12)
      state <- z$state_phys
      a[i,,] <- z$do_mat[,2:3]
      err[i] <- z$ledger$o2_mass_closure_err_t
    }
    d <- v1_layer_pairs(a)
    e <- max(abs(d$residual[!d$clipped]))
    # Rounding at machine precision could change signs at equality.
    n <- sum(d$opposite & pmin(abs(d$mid),abs(d$deep))>1e-10)
    stopifnot(e<1e-10,n==0,sum(!d$clipped)>0,max(abs(err))<1e-8)
    data.frame(model=id,periods=k,pairs=nrow(d),unclipped=sum(!d$clipped),
       max_ratio_resid=e,opposed=n,max_closure_t=if (id=="O4") max(abs(err)) else NA_real_)
  }
  do.call(rbind,lapply(paste0("O",1:4),run))
}

v1_constant_step <- function(recharge=FALSE,z_basin=0) {
  list(z_basin=z_basin,z_inflow=0,river_flow_m3s=if (recharge) 160 else 250,
       halocline_m=if (recharge) 5 else 8,temp_c=15,u_outage=1)
}

# O4 transports the compartment means. Stochastic exposure departures
# are applied after the inventory calculation. Their mass equivalent
# depends on whether they are read as bulk salinity-corrected oxygen.
v1_inventory_check <- function(ctx) {
  p <- ctx$bundle$params
  volume <- c(.55,.25,.20)
  rows <- lapply(0:1,function(z) {
    r <- simulate_harbour_oxygen(v1_constant_step(z_basin=z),phys_model="O4",params=p,dt=1/12)
    pct <- sum(volume*r$do_mat[,3])
    mass <- .sat_mass_tonnes(.65e9,30.25,15)
    data.frame(z_basin=z,inventory_t=r$ledger$o2_deep_inventory_t,
      closure_t=r$ledger$o2_mass_closure_err_t,saturation_t=mass,
      inventory_pct=100*r$ledger$o2_deep_inventory_t/mass,
      exposure_pct=pct,exposure_equivalent_t=pct*mass/100)
  })
  a <- do.call(rbind,rows)
  stopifnot(length(unique(a$inventory_t))==1L,max(abs(a$closure_t))<1e-8,
     abs(a$exposure_equivalent_t[1]-a$inventory_t[1])<1e-10,
     abs(diff(a$exposure_pct)-sum(volume*c(.88,.78,.35))*p$do_env_sd_pct)<1e-10)
  a
}

# Check exactly what the earlier analytical bound covers. Use constant
# temperature, recharge, sediment equilibrium, no stochastic anomalies,
# and no fish. Iterate to test the solution against the implemented
# compartments independently of the analytical flux fraction.
v1_offset_check <- function(ctx) {
  base <- ctx$bundle$params
  injection <- base$aquaculture_o2_demand_tpd
  vol <- c(.55,.25,.20)
  plume <- c(.70,.15,.15)
  grid <- expand.grid(model=c("O3","O4_closed","O4_open"),
                      demand=c("imas_epa","wallis_lower"),
                      setting=c("reference","upper"),stringsAsFactors=FALSE)
  one <- function(i) {
    g <- grid[i,]
    p <- base
    if (g$setting=="upper") {
      p$mhop_effective_efficiency <- v1_limits(ctx,"mhop_effective_efficiency")[2]
      p$o2_plume_habitat_overlap <- v1_limits(ctx,"o2_plume_habitat_overlap")[2]
    }
    D <- if (g$demand=="imas_epa") injection else 4.85
    eta <- p$mhop_effective_efficiency
    w <- p$o2_plume_habitat_overlap
    q <- eta*injection/D
    share <- .7*w*q/(1+.25*q)
    if (g$demand=="imas_epa") stopifnot(abs(share-o3_o4_structural_a2_fraction(eta,w))<1e-12)
    local <- share*plume/vol
    stopifnot(all(local<1),abs(sum(vol*local)-share)<1e-12)
    step <- v1_constant_step(recharge=g$model=="O4_open")
    settle <- function(cut=0,flow=0) {
      s <- list(sed_load_frac=1-cut)
      prev <- matrix(Inf,3,3)
      for (year in 1:80) {
        r <- simulate_harbour_oxygen(step,s,substr(g$model,1,2),g$demand,
                 action=list(o2_inject_tpd=flow,farm_load_cut_frac=cut),
                 params=p,dt=1)
        stopifnot(r$ledger$o2_demand_base_tpd==D,
            abs(r$ledger$o2_mass_closure_err_t)<1e-8,
            r$ledger$recharge_open==(g$model=="O4_open"))
        s <- r$state_phys
        if (max(abs(prev-r$do_mat))<1e-11) return(r)
        prev <- r$do_mat
      }
      stop("Compartment equilibrium did not converge")
    }
    unmodified <- settle()
    source <- settle(.5)
    added <- settle(flow=injection)
    half <- source$do_mat-unmodified$do_mat
    supply <- added$do_mat-unmodified$do_mat
    test <- .5*supply[,3]/half[,3]
    stopifnot(all(half>0),max(abs(supply[,1:2]))<1e-12,
              max(abs(test-local))<1e-10,
              abs(added$ledger$o2_habitat_eff_tpd-share*D)<1e-12)
    data.frame(g,injection_tpd=injection,demand_tpd=D,efficiency=eta,overlap=w,
       basin=share,th=unname(test[1]),sb=unname(test[2]),wha=unname(test[3]),
       max_abs_error=max(abs(test-local)))
  }
  do.call(rbind,lapply(seq_len(nrow(grid)),one))
}
