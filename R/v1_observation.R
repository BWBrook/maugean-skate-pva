# Synthetic and empirical observations share the same six survey designs.
# The predictor-only code below never opens the real catch table.
v1_obs_config <- function(ctx, count_size = NULL, site_precision = NULL, site_ratio = NULL,
                          slope = NULL, size_step = 600, coupling = FALSE, length_cv = 0,
                          length_precision = Inf, soak = NULL, score_site = TRUE,
                          independent_tags = FALSE, drop = NULL) {
  p <- ctx$bundle$params
  cfg <- list(size = count_size %||% p$v1_count_size,
              phi = site_precision %||% p$v1_site_precision, ratio = site_ratio %||% p$v1_site_effort_ratio,
              slope = slope %||% p$cpue_selectivity_slope, size_step = size_step,
              recorded = p$v1_length_recorded, focal = p$v1_focal_share,
              extra_rate = p$v1_extra_cpue, drop = drop %||% p$v1_drop_exit,
              coupling = coupling, length_cv = length_cv, phi_j = length_precision,
              soak = soak %||% p$v1_soak_exponent, score_site = score_site,
              independent_tags = independent_tags)
  stopifnot(cfg$size > 0, cfg$phi > 0, all(cfg$ratio > 0), cfg$slope > 0, length_cv >= 0,
            cfg$phi_j > 0, cfg$soak >= 0, cfg$soak <= 1, length(cfg$ratio) %in% c(1,6))
  cfg
}

v1_exposure <- function(ctx, delta) {
  s <- ctx$survey_eff
  if (delta == 1) return(ctx$exposure)
  s$cpue_deployments * s$mean_soak_hours^delta * s$mean_soak_hours[1]^(1-delta)
}

# Integrate the two sides of the TL threshold separately. Within-age
# lengths are lognormal with the scheduled arithmetic mean and common CV.
v1_retention <- function(tl, l50, slope, cut, cv, nodes = 24L) {
  g <- function(len) {
    x <- outer(len, l50, "-")
    plogis(if (length(slope) == 1L) x*slope else sweep(x, 2L, slope, "*"))
  }
  if (cv == 0) {
    m <- g(tl)
    return(list(large = m*(tl >= cut), small = m*(tl < cut)))
  }
  sdlog <- sqrt(log1p(cv^2))
  mu <- log(tl) - sdlog^2/2
  prob <- plnorm(cut, mu, sdlog)
  integral <- function(left, mass) {
    acc <- 0
    for (u in (seq_len(nodes)-.5)/nodes) {
      q <- pmin(1-1e-15, pmax(1e-15, left + mass*u))
      acc <- acc + g(qlnorm(q, mu, sdlog))
    }
    acc * mass/nodes
  }
  list(large = integral(prob, 1-prob), small = integral(0, prob))
}

# All signatures for a given projection can reuse the same age/sex/zone
# distribution. 'small' indexes the observed TL class, not chronological age.
v1_select <- function(ctx, proj, l50, cfg, slope = cfg$slope, retained = NULL) {
  stopifnot(length(slope) == 1L || length(slope) == length(l50), all(slope > 0))
  g <- retained %||% v1_retention(ctx$tl, l50, slope, cfg$size_step, cfg$length_cv)
  list(large = proj$visits %*% g$large,
       small = proj$visits %*% g$small,
       large_f = proj$visits %*% (g$large * (ctx$sex == "F")),
       small_f = proj$visits %*% (g$small * (ctx$sex == "F")))
}

# Relative effort enters as a WHA:TH odds multiplier, separately from
# annually fluctuating site allocation. Total weight across the two sites
# stays constant. In the absence of deployment weights this is a sensitivity.
v1_visit_weights <- function(ctx, cfg, q_do, q_spring, q_small) {
  d <- ctx$visit
  ratio <- rep_len(cfg$ratio, 6L)[d$yi]
  site <- ifelse(d$zone == 1L, 2/(1+ratio), ifelse(d$zone == 3L, 2*ratio/(1+ratio), 1))
  w <- d$weight * site * exp(q_do * d$deficit + q_spring * (d$month %in% 9:11))
  list(large = w, small = w * exp(q_small * d$deficit))
}

v1_survey <- function(ctx, selected, cfg, q_do = 0, q_spring = 0, q_small = 0) {
  w <- v1_visit_weights(ctx, cfg, q_do, q_spring, q_small)
  d <- ctx$visit
  j <- selected$small * w$small
  a <- selected$large * w$large
  f <- selected$large_f * w$large + selected$small_f * w$small
  sum_year <- function(x, keep = rep(TRUE, nrow(d))) {
    t(rowsum(x[keep, , drop = FALSE], d$yi[keep], reorder = FALSE))
  }
  den <- sum_year(j + a)
  # A dependent diagnostic only. Average within season first, so two
  # spring visits and one winter visit do not manufacture a 2:1 contrast.
  seasonal <- function(mm) {
    take <- d$month %in% mm
    share <- as.vector(rowsum(d$weight[take]/3, d$yi[take], reorder = FALSE))
    if (length(share) != length(.V1_YEARS)) stop("Missing diagnostic season")
    sweep(sum_year(j+a, take), 2L, share, "/")
  }
  sw <- seasonal(9:11)/seasonal(6:8)
  by_zone <- lapply(1:3, function(z) sum_year(j + a, d$zone == z))
  j_by_zone <- lapply(1:3, function(z) sum_year(j, d$zone == z) / by_zone[[z]])
  if (any(!is.finite(den)) || any(den <= 0)) stop("Empty vulnerability denominator")
  list(vulnerable = den, juvenile = sum_year(j) / den, spring_winter = sw,
       wha = by_zone[[3]] / (by_zone[[1]] + by_zone[[3]]),
       female = sum_year(f) / den, j_th = j_by_zone[[1]], j_other = j_by_zone[[2]],
       j_wha = j_by_zone[[3]], wha_all = by_zone[[3]] / den,
       th_all = by_zone[[1]] / den)
}

# Observation parameters and latent drivers are mapped separately. Used for
# off-grid verification and for annual sex-specific length diagnostics.
v1_latent <- function(ctx, z, window_end = 4L) {
  v1_project(ctx, egg_half = z$egg_half, juv_half = z$juv_half, excess = z$excess,
             move = z$move, pulse = z$pulse, window_end = window_end)
}

v1_predict <- function(ctx, z, cfg = v1_obs_config(ctx), window_end = 4L, lengths = FALSE) {
  stopifnot(nrow(z) == 1L)
  if ("slope" %in% names(z)) cfg$slope <- z$slope
  if (isTRUE(z$replacement == 1)) ctx <- v1_replacement(ctx)
  proj <- v1_latent(ctx, z, window_end)
  if (cfg$independent_tags) proj$tel <- v1_tag_survival(ctx, z$excess, window_end)
  sel <- v1_select(ctx, proj, z$l50, cfg)
  s <- v1_survey(ctx, sel, cfg, z$q_do, z$q_spring, z$q_small)
  out <- c(lapply(s, as.numeric), proj[c("tel", "annual", "n14")])
  if (lengths) {
    if (cfg$length_cv > 0) stop("Use length CDF diagnostics only with deterministic length-at-age")
    w <- v1_visit_weights(ctx, cfg, z$q_do, z$q_spring, z$q_small)
    g <- plogis((ctx$tl - z$l50) * cfg$slope)
    small <- ctx$tl < cfg$size_step
    by_length <- proj$visits * outer(w$large, g * (!small)) +
      proj$visits * outer(w$small, g * small)
    probs <- rowsum(by_length, ctx$visit$yi)
    out$length_probs <- probs / rowSums(probs)
    out$length_years <- .V1_YEARS
  }
  out
}

# Scale is explicitly conditional on the chosen Chao interpretation.
# Both branches give identical predicted monitoring counts if q rescales.
v1_scale <- function(pred, anchor, rate, mapping = c("gear", "all")) {
  mapping <- match.arg(mapping)
  initial <- anchor / pred$n14[[mapping]]
  list(n2005 = initial, n2014_all = initial * pred$n14[["all"]],
       q0 = rate / (initial * pred$vulnerable[1]),
       expected_rate = rate * pred$vulnerable / pred$vulnerable[1])
}

# Direct linear-scale interface used by T25 and by the parity tests.
simulate_v1_monthly_trajectory <- function(ctx, hyp, theta) {
  z <- v1_point(ctx, hyp)
  for (key in intersect(names(z), names(theta))) z[[key]] <- theta[[key]]
  p <- v1_predict(ctx, z)
  scale <- exp(theta[["log_n2005"]] + theta[["log_q0"]])
  list(pred_cpue_rate = scale * p$vulnerable,
       pred_cpue_catches = scale * p$vulnerable * ctx$exposure,
       pred_juv_share = p$juvenile, pred_wha_share = p$wha_all,
       pred_n_2014 = p$n14[["all"]] * exp(theta[["log_n2005"]]),
       ad_surv_2018_2019 = p$tel)
}

v1_chao_sd <- function(ctx) {
  row <- ctx$bundle$param_table[ctx$bundle$param_table$parameter == "n0_2014_free_swimming", ]
  log(row$plausible_max / row$plausible_min) / (2 * qnorm(.975))
}

# Draw a single annual pool. The filtered count has its own NB law. Counts
# on additional deployments and sample completeness are ancillary design
# variables. Unpaired published margins imply conditional independence in
# the baseline. The coupled stress test retains the latent joint distribution.
v1_draw <- function(ctx, pred, rate, cfg, anchor = ctx$bundle$params$n0_2014_free_swimming,
                    seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  s <- ctx$survey_eff
  n <- nrow(s)
  c_obs <- rnbinom(n, mu = rate * pred$vulnerable / pred$vulnerable[1] * v1_exposure(ctx, cfg$soak),
                   size = cfg$size)
  raw <- c_obs + rpois(n, (s$all_deployments_app1 - s$cpue_deployments) *
                         s$mean_soak_hours * cfg$extra_rate)
  measured <- rbinom(n, raw, cfg$recorded)
  focal <- rbinom(n, raw, cfg$focal)
  p_w <- pred$wha
  if (is.finite(cfg$phi)) p_w <- rbeta(n, cfg$phi * p_w, cfg$phi * (1 - p_w))
  wha <- rbinom(n, focal, p_w)
  if (isTRUE(cfg$coupling)) {
    # Random sample without replacement from TH, WHA and remaining catches.
    # SB is an explicit proxy only in this misspecification experiment.
    w <- rhyper(n, wha, raw-wha, measured)
    th <- rhyper(n, focal-wha, raw-focal, measured-w)
    juvenile <- rbinom(n, w, pred$j_wha) + rbinom(n, th, pred$j_th) +
      rbinom(n, measured - w - th, pred$j_other)
  } else {
    j <- pred$juvenile
    if (is.finite(cfg$phi_j)) j <- rbeta(n, cfg$phi_j*j, cfg$phi_j*(1-j))
    juvenile <- rbinom(n, measured, j)
  }
  list(survey = data.frame(year = .V1_YEARS, count = c_obs, raw, measured, juvenile, focal, wha),
       tel = simulate_v1_telemetry(pred$tel, cfg$drop),
       chao = rlnorm(1L, log(anchor), v1_chao_sd(ctx)))
}

v1_validate_survey <- function(s) {
  stopifnot(!anyDuplicated(s$year), all(s$year %in% .V1_YEARS),
            all(is.finite(as.matrix(s))), all(as.matrix(s) >= 0),
            all(as.matrix(s) == floor(as.matrix(s))),
            all(s$count <= s$raw), all(s$measured <= s$raw), all(s$focal <= s$raw),
            all(s$juvenile <= s$measured), all(s$wha <= s$focal))
  invisible(TRUE)
}

# Only this adapter reads empirical outcomes. No synthetic or tuning path calls it.
v1_read_surveys <- function(path = "data/historical-observations.csv", train_only = FALSE) {
  n <- if (train_only) length(.V1_TRAIN) else -1L
  d <- utils::read.csv(path, stringsAsFactors = FALSE, nrows = n)
  s <- with(d, data.frame(year, count = cpue_catches, raw = spatial_catch_total,
                         measured = length_sample_n, juvenile = juveniles_lt600mm_n,
                         focal = wha_n_fig8 + th_n_fig8, wha = wha_n_fig8))
  stopifnot(identical(s$year, if (train_only) .V1_YEARS[.V1_TRAIN] else .V1_YEARS))
  v1_validate_survey(s)
  s
}
