# Historical replay ends at the start of 1 January 2026. The first intact
# year of direct profiles then supplies an analogue, with residual fishing.
# A complete observation-year profile is a test input, not a prediction.
baseline_restart_case <- function(ctx, panels, hyp, replacement) {
  z <- v1_point(ctx, hyp)
  key <- v1_history_key(hyp, replacement, 4L, z$egg_half, z$juv_half, z$excess, z$move)
  h <- v1_handoff_history(ctx, key)
  x <- h$ctx
  start <- v1_boundary_state(h, "2018-11-01")
  jan <- v1_boundary_state(h, "2026-01-01")
  at <- (start$index+1L):jan$index
  before <- v1_handoff_path(h, at)
  names(before) <- as.character(h$dates[at])
  response <- switch(hyp, H0="none", HA="none", HE="egg", HX="egg", HJ="juvenile", HM="move")
  field <- panels$direct[seq_len(12L), , ]
  stopifnot(all(substr(dimnames(field)[[1]], 1, 4) == "2012"))
  future <- baseline_path(x, field, response)
  stopifnot(length(at) == 86L, length(future) == 12L,
            all(jan$eggs$mass > 0), max(jan$eggs$elapsed_months) == x$tau-1L)
  list(code = paste(hyp, replacement, sep = "_"), history = h, start = start, jan = jan,
       at = at, before = before, future = future, ctx = x)
}

baseline_check_history <- function(case) {
  x <- case$ctx
  h <- case$history
  input <- baseline_stock(case$start, x)
  whole <- baseline_project(x, input, c(case$before, case$future), retain = TRUE)
  old <- baseline_project(x, input, case$before)
  n <- length(case$at)
  stopifnot(identical(old$last, whole$states[[n+1L]]))
  resumed <- baseline_project(x, unserialize(serialize(old$last, NULL)), case$future, retain = TRUE)
  stopifnot(identical(resumed$states, whole$states[(n+1L):(n+13L)]))
  # Rebuild each sex, month-of-age and zone at each historical boundary.
  # Marked animals have the maturity fraction of their cohort at the start.
  gaps <- matrix(NA_real_, n, 4L)
  for (t in seq_len(n)) {
    y <- whole$states[[t+1L]]
    ref <- baseline_stock(v1_boundary_state(h, y$date), x)
    fraction <- numeric(length(x$age))
    alive <- which(x$age >= t)
    fraction[alive] <- h$mature[alive-t]
    expected <- sweep(ref$fish, 2L, fraction, "*")
    gaps[t, ] <- c(max(abs(y$fish-ref$fish)), max(abs(y$mature-ref$mature)),
                   max(abs(y$marked-expected)), max(abs(y$upper-ref$upper), abs(y$deep-ref$deep)))
  }
  expected <- h$p$history[case$at, c("laid","hatched","egg_loss")]
  obs <- whole$trace[1L+seq_len(n), c("laid","hatched","lost_eggs")]
  flow_error <- max(abs(expected - as.matrix(obs)))
  nov <- as.Date(paste0(2018:2024, "-11-01"))
  rows <- match(nov, old$trace$date)
  census_error <- max(abs(as.matrix(old$trace[rows, c("living", "mature_n", "females")]) -
                          h$p$annual[as.character(2018:2024), c("all", "mature", "female")]))
  # A second start from the independently reconstructed boundary. Re-mark
  # those mature on 1 January for the comparison with the individual model.
  start <- baseline_stock(case$jan, x)
  fresh <- baseline_project(x, start, case$future)
  quantities <- c("living","mature_n","females","young","wha","n_capsules")
  boundary_error <- max(abs(as.matrix(fresh$trace[quantities] - resumed$trace[quantities])))
  stopifnot(fresh$trace$date[11] == as.Date("2026-11-01"))
  # Every hatch over the first seven steps comes from the initial egg queue.
  # A capsule at elapsed age tau-k has k exposures still to face.
  u <- d <- rep(1, 3L)
  first <- numeric(x$tau)
  for (k in seq_len(x$tau)) {
    j <- x$tau-k+1L
    step <- case$future[[k]]
    u <- u*step$egg_surv_month_shallow
    d <- d*step$egg_surv_month_deep
    first[k] <- x$schedule$params$H^(k/x$tau) * sum(start$upper[, j]*u + start$deep[, j]*d)
  }
  hatch_error <- max(abs(first - fresh$trace$hatched[seq_len(x$tau)+1L]))
  stopifnot(max(gaps, flow_error, census_error, boundary_error, hatch_error) < 1e-9)
  data.frame(case = case$code, months = n, fish_error = max(gaps[,1]), maturity_error = max(gaps[,2]),
             marked_error = max(gaps[,3]), egg_error = max(gaps[,4]), flow_error,
             census_error, boundary_error, hatch_error,
             jan_females_per_1000 = 1000*fresh$trace$females[1]/case$jan$free,
             jan_eggs_per_1000 = 1000*fresh$trace$n_capsules[1]/case$jan$free,
             nov_females_per_1000_initial = 1000*fresh$trace$females[11]/case$jan$free)
}

baseline_spec <- function(init, x, path, seed) {
  draw <- v1_handoff_draw(init, x$schedule, n = 800L, seed = seed)
  draw$tau <- x$tau
  draw$deep <- x$bundle$params$egg_depth_deep_share
  model <- v1_handoff_model(draw, path, x$schedule)
  OpenPVA::compile_scenario(model, n_runs = 1L, seed = seed+1000000L)
}

baseline_checkpoint <- function(case, seed) {
  # Run from November 2025 through December 2026. Test a serialised
  # checkpoint against an uninterrupted execution of the compiled steps.
  idx <- tail(case$at, 2L)
  start <- v1_boundary_state(case$history, "2025-11-01")
  path <- c(tail(case$before, 2L), case$future)
  stopifnot(start$index+1L == idx[1L], names(path)[3L] == as.character(case$jan$date))
  spec <- baseline_spec(start, case$ctx, path, seed)
  driver <- function(split) {
    set.seed(seed+2000000L)
    state <- spec$init_fun()
    original <- state$globals$n_capsules
    rows <- vector("list", 14L)
    for (i in seq_along(rows)) {
      if (split && i == 3L) {
        raw <- serialize(list(state = state, rng = .Random.seed, cursor = i,
                              date = names(path)[i]), NULL)
        rm(state)
        set.seed(0L)
        restore <- unserialize(raw)
        state <- restore$state
        assign(".Random.seed", restore$rng, envir = .GlobalEnv)
        stopifnot(restore$cursor == i, restore$date == "2026-01-01")
      }
      r <- OpenPVA::execute_processes(state, spec$processes, time = i-1L, dt = spec$dt)
      state <- r$state
      cap <- state$globals$capsules
      stopifnot(all(cap$elapsed_months == i-1L-cap$lay_time), all(cap$elapsed_months %in% 0:6),
                r$census$n_capsules == length(cap$elapsed_months), r$census$bathurst == 0)
      rows[[i]] <- r
    }
    # execute_processes() supplies a one-interval accounting table.
    bind <- function(k) do.call(rbind, lapply(rows, function(r) r[[k]]))
    accounting <- bind("accounting")
    accounting$run <- 1L
    complete <- list(events = bind("events"), census = bind("census"), accounting = accounting)
    eggs <- verify_capsule_accounting(complete, original)
    stock <- OpenPVA::summarise_accounting(accounting)
    stopifnot(nrow(eggs) == 14L, nrow(stock) == 14L, all(eggs$reconciled),
              all(stock$reconciled), all(stock$n_end == complete$census$living),
              all(stock$n_start == c(800L, head(stock$n_end, -1L))))
    list(rows = rows, rng = .Random.seed)
  }
  a <- .with_isolated_rng(seed, driver(FALSE))
  b <- .with_isolated_rng(seed, driver(TRUE))
  stopifnot(identical(a, b))
  invisible(TRUE)
}

baseline_individual_inputs <- function(case) {
  list(init = case$jan, path = case$future, schedule = case$ctx$schedule,
       deep = case$ctx$bundle$params$egg_depth_deep_share, tau = case$ctx$tau)
}

baseline_individual_targets <- function(case, n = 800L) {
  x <- case$ctx
  z <- baseline_project(x, baseline_stock(case$jan, x, n), case$future)$trace
  data.frame(month = 0:12, z[c("living", "mature_n", "females", "young", "wha", "n_capsules", "marked")],
             laid = cumsum(z$laid), hatched = cumsum(z$hatched))
}
