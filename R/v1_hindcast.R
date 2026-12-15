# Training, conditional prediction, and full-period reporting share one
# implementation. The training code can run with only three rows present.

v1_input <- function(ctx, full = FALSE) {
  s <- v1_read_surveys(train_only = !full)
  tel <- read.csv("data/telemetry-2019-individuals.csv")
  list(survey = s, tel = v1_telemetry_counts(tel),
       chao = ctx$bundle$params$n0_2014_free_swimming,
       exits_survive = v1_telemetry_counts(tel,"exits_survive"),
       exits_die = v1_telemetry_counts(tel,"exits_die"))
}

v1_logmean <- function(x) v1_logsum(x)-log(length(x))
v1_weighted_logmean <- function(x, weight) v1_logsum(x+log(weight/sum(weight)))

# Compare pre-specified conditioning choices. Unless a factor is held
# fixed explicitly, nuisance levels are integrated with their declared
# prior mass. The site block is a sensitivity only.
v1_conditional_evidence <- function(ctx, lib, fit, d, settings) {
  mark <- fit$size$total
  count <- fit$counts$total
  v <- c(primary = fit$log_ev, survey_only = fit$no_tag_ev,
         counts_only = fit$counts_ev, tags_only = v1_logmean(fit$tag))
  for (key in c("delta","k")) {
    attr <- fit$counts$nodes[[key]]
    for (x in unique(attr)) {
      cfix <- v1_row_logmean(fit$counts$logmass[,attr == x,drop = FALSE])
      v[paste(key,x,sep = "_")] <- v1_logmean(cfix + mark + fit$tag)
    }
  }
  for (j in seq_along(fit$size$phi)) {
    v[paste0("phi_j_",fit$size$phi[j])] <- v1_logmean(count + fit$size$logmass[,j] + fit$tag)
  }
  for (fate in c("exits_survive","exits_die")) {
    if (!is.null(d[[fate]])) v[fate] <- v1_logmean(count + mark + v1_tag_mass(lib,d[[fate]]))
  }
  for (b in v1_limits(ctx,"v1_tag_annual_survival")) {
    keys <- unique(lib$z$excess)
    tag <- vapply(keys,function(p) {
      ls <- log(v1_tag_survival(ctx,p,lib$window_end,b))/.v1_days
      sum(ls*d$tel$alive_days + log(-expm1(ls))*d$tel$failures)
    },numeric(1))
    v[paste0("tag_survival_",b)] <- v1_logmean(count + mark + tag[match(lib$z$excess,keys)])
  }
  x <- d$survey
  ix <- match(x$year,.V1_YEARS)
  w <- lib$pred$wha[,ix,drop = FALSE]
  site <- do.call(cbind,lapply(settings$phi_w,function(prec) v1_mark_ll(w,x$wha,x$focal,prec)))
  v["site_included"] <- v1_logmean(fit$loglik + v1_row_logmean(site))
  for (id in c(0,1)) {
    flag <- lib$z$replacement == id
    if (any(flag)) v[paste0("replacement_",id)] <- v1_logmean(fit$loglik[flag])
  }
  # Concentrate prior support on the central half of each active interval.
  # Hold background levels fixed in this comparison. Exclude inactive NAs.
  keep <- rep(TRUE,nrow(lib$z))
  for (key in setdiff(names(lib$z),c("hyp","replacement","pulse"))) {
    u <- lib$z[[key]]
    if (length(unique(u)) == 1L) next
    inside <- abs(u-mean(range(u))) <= .25*diff(range(u)) + 1e-10
    if (any(inside)) keep <- keep & inside
  }
  if (any(keep)) v["central_half"] <- v1_logmean(fit$loglik[keep])
  data.frame(branch = names(v), log_ev = unname(v))
}

v1_target_atoms <- function(lib, fit) {
  aggregate_mass <- function(w) as.vector(rowsum(w,lib$state,reorder = FALSE))
  prior <- aggregate_mass(rep(1/nrow(lib$z),nrow(lib$z)))
  posterior <- aggregate_mass(fit$weights)
  survey <- aggregate_mass(v1_softmax(fit$counts$total+fit$size$total))
  first <- which(!duplicated(lib$state))
  do.call(rbind, lapply(c("all","gear"),function(m) {
    vals <- do.call(rbind,lapply(lib$summaries,v1_demographic_targets,mapping = m))
    data.frame(mapping = m, state = seq_along(prior), prior, posterior, survey,
               lib$z[first,c("egg_half","juv_half","excess","move","pulse","replacement")],
               vals,row.names = NULL)
  }))
}

v1_fit_component <- function(ctx, component, d, settings, seed, n = 8192L, small = FALSE,
                             pulse = FALSE, config = v1_analysis_config(ctx)) {
  x <- v1_timing(ctx,component$calendar)
  lib <- v1_analysis_library(x, component$hyp, config, component$window, small, pulse)
  fit <- v1_marginal(x,lib,d,settings)
  training <- identical(d$survey$year,.V1_YEARS[.V1_TRAIN])
  stopifnot(training || identical(d$survey$year,.V1_YEARS))
  ev <- v1_conditional_evidence(x,lib,fit,d,settings)
  pars <- v1_marginals(lib,fit)
  seasons <- lib$pred$spring_winter
  season_pred <- t(vapply(seq_along(.V1_YEARS),function(j)
    v1_quantile(seasons[,j],fit$weights,c(.025,.5,.975)),numeric(3)))
  ans <- list(evidence = ev, parameters = pars,
              grid_n = nrow(lib$z),
              seasonal = data.frame(year = .V1_YEARS, lo = season_pred[,1], median = season_pred[,2],
                                    hi = season_pred[,3]))
  if (training) {
    ans$future <- v1_future_nodes(x,lib,fit,d,settings,n,seed)
    # Keep only training factors needed for exact block scoring later.
    ans$training_mass <- list(size = fit$size$total, counts = fit$counts$total)
  } else {
    ans$target <- v1_target_atoms(lib,fit)
    ans$full_mass <- list(size = fit$size$total, counts = fit$counts$total, tag = fit$tag)
    # Sex and binned lengths are dependent diagnostics. One reference
    # projection per component, explicitly selected for inspection.
    i <- which.max(fit$weights)
    ans$modal <- lib$z[i,]
    if (config$length_cv == 0) {
      pred <- v1_predict(x,lib$z[i,],config,component$window,lengths = TRUE)
      ans$length_cdf <- v1_length_cdf(x,pred)
    }
  }
  ans
}

v1_bind <- function(design, pieces, key) {
  a <- do.call(rbind,lapply(seq_along(pieces),function(i) {
    b <- pieces[[i]][[key]]
    if (is.null(b)) return(NULL)
    data.frame(component = i, b, row.names = NULL)
  }))
  rownames(a) <- NULL
  cbind(design[a$component,c("hyp","calendar","window")],a,row.names = NULL)
}

v1_run_components <- function(ctx, d, settings, workers = 1L, small = FALSE, n = 8192L,
                              seed = 893000L, ...) {
  design <- v1_component_design(settings)
  design$component <- seq_len(nrow(design))
  # Distribute the most expensive hypotheses across workers.
  ix <- order(match(design$hyp,rev(.V1_HYPOTHESES)))
  objs <- v1_map(ix, function(i) v1_fit_component(ctx,design[i,],d,settings,
                                                seed + i, n = n, small = small, ...),workers)
  pieces <- objs[order(ix)]
  evidence <- v1_bind(design,pieces,"evidence")
  p <- subset(evidence,branch == "primary")
  stopifnot(identical(p$component,design$component))
  design$log_ev <- p$log_ev
  design$structural_nodes <- vapply(pieces,"[[",integer(1),"grid_n")
  design$post <- v1_softmax(log(design$prior)+design$log_ev)
  design$within <- ave(design$post,design$hyp,FUN = function(x) x/sum(x))
  list(design = design, pieces = pieces, evidence = evidence,
       parameters = v1_bind(design,pieces,"parameters"),
       seasonal = v1_bind(design,pieces,"seasonal"))
}

v1_aggregate_evidence <- function(run) {
  a <- run$evidence
  a$weight <- run$design$prior[a$component]
  base <- subset(a,branch == "primary")
  # These extra branches fix one calendar or event window. Windows have no
  # effect outside HA and HX, whose prior model weights must not decrease.
  by_cal <- lapply(unique(base$calendar),function(cal) {
    d <- base[base$calendar == cal, ]
    d$branch <- paste0("calendar_",cal)
    d
  })
  by_win <- lapply(unique(base$window),function(win) {
    d <- base[!base$hyp %in% c("HA","HX") | base$window == win, ]
    d$branch <- paste0("window_",win)
    d
  })
  a <- do.call(rbind,c(list(a),by_cal,by_win))
  out <- v1_group(a,c("branch","hyp"),function(x)
    data.frame(log_ev = v1_weighted_logmean(x$log_ev,x$weight)))
  prior <- tapply(run$design$prior,run$design$hyp,sum)
  out$model_prior <- as.numeric(prior[out$hyp])
  out$post <- ave(log(out$model_prior)+out$log_ev,out$branch,FUN = v1_softmax)
  out
}

v1_block_scores <- function(train,full,telemetry = TRUE) {
  common <- c("hyp","calendar","window","prior","component","structural_nodes")
  stopifnot(identical(train$design[common],full$design[common]))
  design <- train$design
  # log p(test counts | all training data) uses the full count likelihood
  # and training marks. Joint log p(test counts, test marks | training)
  # is the increment in the integrated log evidence.
  design$log_both <- full$design$log_ev
  if (!telemetry) {
    design$log_ev <- subset(train$evidence,branch=="survey_only")$log_ev
    design$log_both <- subset(full$evidence,branch=="survey_only")$log_ev
  }
  design$log_count <- vapply(seq_along(train$pieces),function(i) {
    x <- train$pieces[[i]]$training_mass
    y <- full$pieces[[i]]$full_mass
    stopifnot(length(x$size) == length(y$counts))
    v1_logmean(y$counts + x$size + if (telemetry) y$tag else 0)
  },numeric(1))
  by <- split(seq_len(nrow(design)),design$hyp)
  by$mixture <- seq_len(nrow(design))
  do.call(rbind,lapply(names(by),function(h) {
    x <- design[by[[h]],]
    agg <- function(ll) v1_weighted_logmean(ll,x$prior)
    count <- agg(x$log_count)-agg(x$log_ev)
    both <- agg(x$log_both)-agg(x$log_ev)
    data.frame(model = h, counts = count, size_given_counts = both-count, joint = both)
  }))
}

# A forecast stores count draws, conditional size/site probabilities and
# the expectation of the seasonal diagnostic. Test denominators remain
# sealed until interval evaluation.
v1_forecasts <- function(train, n = 32768L, seed = 639000L) {
  design <- train$design
  nodes <- lapply(train$pieces,"[[","future")
  by <- split(seq_len(nrow(design)),design$hyp)
  by$mixture <- seq_len(nrow(design))
  setNames(lapply(seq_along(by),function(i) {
    ix <- by[[i]]
    v1_mix_nodes(nodes[ix],design$post[ix],n,seed+i)
  }),names(by))
}

v1_forecast_table <- function(forecasts, test = NULL, seed = 655000L) {
  denom <- if (is.null(test)) NULL else test$survey[c("year","measured","focal")]
  do.call(rbind,lapply(seq_along(forecasts),function(k) {
    sims <- v1_future_sim(forecasts[[k]],seed+k,denom)
    do.call(rbind,lapply(seq_along(sims),function(i) {
      yy <- sims[[i]]
      if (!is.null(test)) yy <- yy[,c("count","juvenile","wha"),drop = FALSE]
      q <- t(apply(yy,2,quantile,probs = c(.025,.05,.25,.50,.75,.95,.975),names = FALSE,type = 1))
      colnames(q) <- c("p025","p05","p25","p50","p75","p95","p975")
      out <- data.frame(model = names(forecasts)[k],year = .V1_YEARS[.V1_TEST[i]],
                        metric = rownames(q), q, row.names = NULL)
      if (!is.null(test)) {
        out$observed <- as.numeric(unlist(test$survey[i,out$metric]))
        out$covered <- out$observed >= out$p025 & out$observed <= out$p975
      }
      out
    }))
  }))
}
