# Moreno et al. (2020), Table 2 and p. 28, footnote 2.
# A recorded mortality date is the last day alive. An animal is at risk
# from the day after tagging to the event or last monitored day inclusive.
.v1_months <- seq(as.Date("2018-11-01"), as.Date("2019-11-01"), by = "month")
.v1_days <- as.integer(diff(.v1_months))
.v1_origin <- .v1_months[1L] - 1L
.v1_stop <- as.Date("2019-10-27")
.v1_tag_dates <- rep(as.Date(paste0("2018-11-", c(13, 14, 15, 17))), c(15, 2, 1, 7))

# day numbers are 1-based from 1 November
.v1_tel_basis <- function() {
  mo <- rep(seq_along(.v1_days), .v1_days)
  risk <- outer(mo, seq_len(12L), "==") * 1
  list(mo = mo, exposure = apply(risk, 2L, cumsum),
       study_end = as.integer(.v1_stop - .v1_origin),
       starts = as.integer(.v1_tag_dates - .v1_origin))
}
.v1_tel <- .v1_tel_basis()

v1_telemetry_counts <- function(tel, censoring = c("right_censored_km", "exits_survive", "exits_die")) {
  censoring <- match.arg(censoring)
  start <- as.integer(as.Date(tel$release_date) - .v1_origin)
  last <- as.integer(as.Date(tel$end_date) - .v1_origin)
  exit <- tel$fate == "exited_censored"
  dead <- tel$fate == "dead"
  if (anyNA(c(start, last, exit, dead)) || any(!tel$fate %in% c("dead", "survived", "exited_censored")) ||
      any(start < 1 | last < start | last + dead > .v1_tel$study_end)) stop("Invalid telemetry records")
  if (censoring == "exits_survive") last[exit] <- .v1_tel$study_end
  if (censoring == "exits_die") dead[exit & last < .v1_tel$study_end] <- TRUE
  # The event day contributes log(1-S_day), not a further log(S_day).
  list(alive_days = colSums(.v1_tel$exposure[last, , drop = FALSE] -
                              .v1_tel$exposure[start, , drop = FALSE]),
       failures = tabulate(.v1_tel$mo[last[dead] + 1L], nbins = 12L))
}

telemetry_event_time_loglik <- function(tel_df, s_month_2018_2019, censoring = "right_censored_km") {
  counts <- v1_telemetry_counts(tel_df, censoring)
  if (length(s_month_2018_2019) != 12L || any(s_month_2018_2019 <= 0 | s_month_2018_2019 >= 1))
    stop("Need interior survival probabilities for 12 calendar months")
  ls <- log(s_month_2018_2019) / .v1_days
  sum(counts$alive_days * ls + counts$failures * log(-expm1(ls)))
}

# No observed fates or exit dates are passed into synthetic studies.
simulate_v1_telemetry <- function(s_month, exit_prob, return_dates = FALSE) {
  stopifnot(length(s_month) == 12, all(s_month > 0 & s_month < 1),
            exit_prob >= 0, exit_prob < 1)
  cum <- cumsum(rep(-log(s_month) / .v1_days, .v1_days))
  start <- .v1_tel$starts
  d <- findInterval(cum[start] + rexp(length(start)), cum) + 1L
  # Independent departure at the end of a survived day. Death wins a same-day tie.
  q <- -expm1(log1p(-exit_prob) / 348)
  e <- if (q > 0) start + 1L + rgeom(length(start), q) else rep(Inf, length(start))
  dead <- d <= pmin(e, .v1_tel$study_end)
  last <- pmin(d - 1, e, .v1_tel$study_end)
  if (return_dates) {
    return(data.frame(release_date = .v1_tag_dates, end_date = .v1_origin + last,
                      followup_days = last - start + dead,
                      fate = ifelse(dead, "dead", ifelse(e < .v1_tel$study_end, "exited_censored", "survived"))))
  }
  list(alive_days = colSums(.v1_tel$exposure[last, ] - .v1_tel$exposure[start, ]),
       failures = tabulate(.v1_tel$mo[d[dead]], nbins = 12L))
}

# The historical monitoring array samples large, tagged skates, not a
# random sample of the model's November mature cohort. Do not charge the
# tagged animals for truncation of old ages in that population projection.
v1_tag_survival <- function(ctx, excess, window_end, baseline = ctx$bundle$params$v1_tag_annual_survival) {
  stopifnot(window_end %in% c(4L, 7L, 12L), baseline > 0, baseline < 1,
            length(excess) == 1L, excess >= 0, excess < 1)
  weight <- numeric(12L)
  if (window_end == 12L) weight <- .v1_days/365 else weight[2L + seq_len(window_end)] <- 1/window_end
  baseline^(.v1_days/365) * (1-excess)^weight
}

# Standalone window/censoring diagnostic, never a prior on the same event.
v1_telemetry_sensitivity <- function(ctx, tel, independent = TRUE) {
  baseline <- if (independent) v1_tag_survival(ctx, 0, 4L) else v1_project(ctx)$tel
  design <- expand.grid(last_month = c(4L, 7L, 12L),
                        censoring = c("right_censored_km", "exits_survive", "exits_die"),
                        stringsAsFactors = FALSE)
  do.call(rbind, lapply(seq_len(nrow(design)), function(i) {
    n <- design$last_month[i]
    sm <- function(p) {
      if (independent) return(v1_tag_survival(ctx, p, n))
      if (n == 12L) return(baseline * (1-p)^(.v1_days/365))
      v <- baseline
      v[2L + seq_len(n)] <- v[2L + seq_len(n)] * (1 - p)^(1 / n)
      v
    }
    obj <- function(p) telemetry_event_time_loglik(tel, sm(p), design$censoring[i])
    opt <- optimize(obj, c(0, .999), maximum = TRUE, tol = 1e-9)
    # Likelihood support limits on the cumulative excess probability.
    dev <- function(p) 2 * (opt$objective - obj(p)) - qchisq(.95, 1)
    bound <- function(edge) if (dev(edge) <= 0) edge else uniroot(dev, sort(c(opt$maximum, edge)))$root
    exposure <- .v1_tel$exposure[.v1_tel$study_end, ] - .v1_tel$exposure[.v1_tel$starts[1L], ]
    data.frame(design[i, ], excess = opt$maximum, lower = bound(0), upper = bound(.999),
               survival_348d = exp(sum(exposure * log(sm(opt$maximum)) / .v1_days)), loglik = opt$objective)
  }))
}
