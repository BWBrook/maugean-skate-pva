# Protocol for the conditional hindcast after independent review. The earlier
# synthetic experiments retain their own observation settings for replay.
v1_analysis_config <- function(ctx, ...) {
  p <- ctx$bundle$params
  defaults <- list(ctx = ctx, score_site = FALSE, independent_tags = TRUE,
                   length_precision = p$v1_length_precision, drop = p$v1_net_departure)
  do.call(v1_obs_config, modifyList(defaults, list(...)))
}

v1_analysis_library <- function(ctx, h, cfg = v1_analysis_config(ctx), window_end = 4L,
                                small = FALSE, pulse = FALSE, grid = NULL, ...) {
  v1_library(ctx, h, cfg, window_end, grid, small = small, pulse = pulse, backgrounds = TRUE,
             slopes = if (small) c(.010,.025,.050) else v1_slopes(ctx), ...)
}

# The seven generating cases and explicit departures from the reference
# observation law for an independent assessment of power and calibration.
v1_power_cases <- function(ctx) {
  chosen <- v1_cases(ctx)
  p <- ctx$bundle$params
  make <- function(z, cfg = v1_analysis_config(ctx), end = 4L) {
    list(z = z, cfg = cfg, pred = v1_predict(ctx,z,cfg,end), rate = p$v1_cpue_anchor,
         window_end = end)
  }
  cases <- setNames(lapply(.V1_HYPOTHESES, function(h) {
    z <- chosen[[paste0("null_",h)]]$z
    z$pulse <- 1
    make(z)
  }), .V1_HYPOTHESES)
  cases$steep <- make(v1_point(ctx, "H0", l50 = 594), v1_analysis_config(ctx, slope = .0425))
  cases$scatter <- make(v1_point(ctx, "H0"), v1_analysis_config(ctx, length_cv = p$v1_length_cv))
  cases$site_step <- make(v1_point(ctx, "H0"),
                          v1_analysis_config(ctx,site_ratio = c(.5,.5,2,2,2,2)))
  cases$noisy <- make(v1_point(ctx, "H0"), v1_analysis_config(ctx,count_size = 2, length_precision = 20))
  cases$positive_control <- cases$H0
  # Deliberately implausible, rotating size composition. Tests that
  # absolute misfit can be recovered even when all real models fail.
  cases$positive_control$pred$juvenile <- c(.04,.93,.04,.93,.04,.93)
  cases
}

# HM is exactly observationally equivalent to H0 for the primary count,
# size and independent-tag blocks under equal effort. Verify this identity
# over the whole grid before re-using its bootstrap values.
v1_assert_neutral <- function(ref, hm) {
  cols <- c("l50","slope","replacement")
  key <- function(z) do.call(paste,z[cols])
  ix <- match(key(hm$z),key(ref$z))
  stopifnot(!anyNA(ix), !ref$cfg$score_site, !hm$cfg$score_site,
            ref$cfg$independent_tags, hm$cfg$independent_tags,
            length(unique(tabulate(ix))) == 1L,
            max(abs(ref$mu[ix, ]/hm$mu-1)) < 1e-10,
            max(abs(ref$pred$juvenile[ix, ] - hm$pred$juvenile)) < 1e-10,
            max(abs(ref$log_s[ref$state[ix], ] - hm$log_s[hm$state, ])) < 1e-10)
  invisible(TRUE)
}

v1_power_one <- function(ctx, libs, gen, seed, B) {
  d <- v1_rep(ctx, gen, seed)
  tags <- v1_blocks(libs$HA, d)$telemetry
  rows <- lapply(setdiff(.V1_HYPOTHESES, "HM"), function(h) {
    lib <- libs[[h]]
    x <- v1_bootstrap(ctx, lib, d, B, seed + 30000000L + match(h, .V1_HYPOTHESES)*1000000L)
    data.frame(hyp = h, seed = seed, B = B, observed = x$fitted$stat,
               p = x$p, reject = x$p < .05, count_p = x$p_components[1],
               length_p = x$p_components[2], tag_p = x$p_components[4])
  })
  stopifnot(all(is.finite(tags)))
  a <- do.call(rbind, rows)
  rbind(a, transform(a[a$hyp == "H0", ], hyp = "HM"))
}
