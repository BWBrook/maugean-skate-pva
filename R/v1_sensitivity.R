# One-at-a-time perturbations for the descriptive full-period analysis.
# For comparability every row uses the central calendar and January-April
# event window. These checks never change the primary support or weights.
v1_stresses <- function(ctx) {
  p <- ctx$bundle$params
  b <- v1_limits(ctx,"max_age")
  r <- v1_limits(ctx,"v1_site_effort_ratio")
  cut <- v1_limits(ctx,"v1_gear_cut_mm")
  egg <- v1_limits(ctx,"egg_depth_deep_share")
  gear <- p$v1_gear_cut_mm
  list(reference = list(),
       app1 = list(appendix = TRUE), scatter = list(cv = p$v1_length_cv),
       scatter_high = list(cv = v1_limits(ctx,"v1_length_cv")[2]),
       effort_up = list(site = rep(r,c(2,4))), effort_down = list(site = rep(rev(r),c(2,4))),
       no_gill = list(no_gill = TRUE), gill_selected = list(gill_tl = gear),
       acute_large = list(acute_tl = 620), earlier_climatology = list(climatology = TRUE),
       conversion_low = list(do_shift = -1), conversion_high = list(do_shift = 1),
       egg_shallow = list(deep = egg[1]), egg_deep = list(deep = egg[2]),
       early_cap = list(age = b[1]), late_cap = list(age = b[2]),
       early_mcy = list(age = b[1],mode = "m_cy_updated"),
       late_mcy = list(age = b[2],mode = "m_cy_updated"),
       maturity_growth = list(maturity = "p_mature_vbgf"),
       cut_low = list(gear_cut = cut[1]), cut_high = list(gear_cut = cut[2]),
       extra_cohort = list(pulse = TRUE))
}

v1_stress_context <- function(ctx, spec) {
  b <- ctx$bundle
  f <- ctx$forcing
  if (!is.null(spec$age)) b$params$max_age <- spec$age
  if (!is.null(spec$gear_cut)) b$params$v1_gear_cut_mm <- spec$gear_cut
  if (!is.null(spec$deep)) b$params$egg_depth_deep_share <- spec$deep
  if (isTRUE(spec$no_gill)) f$gillnet_mort_annual[] <- 0
  if (!is.null(spec$do_shift)) {
    f$do_pct[] <- pmax(0,f$do_pct + spec$do_shift*f$do_conv_se)
  }
  if (isTRUE(spec$climatology)) {
    start <- as.Date("2011-10-01")
    for (m in 1:12) {
      ii <- which(f$dates >= start & f$year <= 2013 & f$month == m)
      stopifnot(length(ii) >= 2)
      val <- apply(f$do_pct[ii,,,drop=FALSE],c(2,3),mean)
      for (j in which(f$dates < start & f$month == m)) f$do_pct[j,,] <- val
    }
  }
  .build_v1_static_context(b,f,effort=ctx$survey_eff,maturity_col=spec$maturity %||% ctx$maturity_col,
                           longevity_mode=spec$mode %||% ctx$longevity_mode,
                           acute_tl=spec$acute_tl,gill_tl=spec$gill_tl)
}

v1_stress_input <- function(d, spec, appendix) {
  if (isTRUE(spec$appendix)) {
    x <- subset(appendix,role=="sensitivity")
    stopifnot(identical(x$year,d$survey$year))
    d$survey$measured <- x$ge600+x$lt600
    d$survey$juvenile <- x$lt600
    v1_validate_survey(d$survey)
  }
  d
}

v1_stress_one <- function(ctx, spec, h, d, settings, small=FALSE) {
  x <- v1_stress_context(ctx,spec)
  cfg <- v1_analysis_config(x,length_cv=spec$cv %||% 0,
                            site_ratio=spec$site %||% x$bundle$params$v1_site_effort_ratio)
  lib <- v1_analysis_library(x,h,cfg,small=small,pulse=isTRUE(spec$pulse))
  tr <- v1_marginal(x,lib,v1_fold(d,"train"),settings)
  full <- v1_marginal(x,lib,d,settings)
  atoms <- v1_target_atoms(lib,full)
  a <- subset(atoms,mapping=="all")
  g <- subset(atoms,mapping=="gear")
  w <- a$posterior
  stopifnot(abs(sum(w)-1) < 1e-8)
  data.frame(hyp=h,log_train=tr$log_ev,log_full=full$log_ev,log_survey=full$no_tag_ev,
             log_score=full$log_ev-tr$log_ev,pr_decline=sum(w[a$lambda_endpoint < 1]),
             lambda=v1_quantile(a$lambda_endpoint,w,.5),survival=v1_quantile(a$survival,w,.5),
             mature_all=v1_chao_quantile(ctx,a$adult_arithmetic,w,.5),
             mature_gear=v1_chao_quantile(ctx,g$adult_arithmetic,w,.5))
}

v1_run_stresses <- function(ctx,d,settings,appendix,workers=1L,small=FALSE) {
  cases <- v1_stresses(ctx)
  jobs <- expand.grid(hyp=rev(.V1_HYPOTHESES),case=names(cases),stringsAsFactors=FALSE)
  # Only HX contains the retrospective recruitment pulse.
  jobs <- subset(jobs,case!="extra_cohort" | hyp=="HX")
  jobs <- jobs[order(jobs$hyp),]
  ans <- v1_map(seq_len(nrow(jobs)),function(i) {
    job <- jobs[i,]
    spec <- cases[[job$case]]
    alt <- v1_stress_input(d,spec,appendix)
    data.frame(case=job$case,v1_stress_one(ctx,spec,job$hyp,alt,settings,small))
  },workers)
  out <- do.call(rbind,ans)
  keep <- out$case=="reference" & out$hyp!="HX"
  out <- rbind(out,transform(out[keep,],case="extra_cohort"))
  prior <- v1_component_design(settings)
  mass <- tapply(prior$prior,prior$hyp,sum)
  stopifnot(nrow(out)==length(cases)*7L, !anyDuplicated(out[c("case","hyp")]),!anyNA(out))
  out$post <- ave(log(mass[out$hyp])+out$log_full,out$case,FUN=v1_softmax)
  for (h in .V1_HYPOTHESES) {
    a <- subset(out,hyp==h & case %in% c("reference","cut_low","cut_high"))
    stopifnot(diff(range(a$log_full)) < 1e-9, diff(range(a$mature_all)) < 1e-8,
              a$mature_gear[a$case=="cut_high"] >= a$mature_gear[a$case=="cut_low"])
  }
  out[order(out$case,out$hyp),]
}
