# Constructed populations only. Never apply new density feedback to a V1
# population at the boundary. All runs start at the same phase of the year.
source("scripts/baseline_setup.R")
source("R/baseline_oxygen.R")
source("R/baseline_projection.R")
source("R/baseline_regulation.R")
write <- baseline_arg()
ctx <- baseline_context()
b <- ctx$bundle
p <- b$params
K <- p$k_harbour_free_swimming
eq <- subset(read.csv(file.path(baseline_dir, "equilibria.csv")), cap == p$max_age)
ref <- subset(read.csv(file.path(baseline_dir, "recovery-annual.csv")), shock == "all")
field <- baseline_panels(ctx)$direct
stopifnot(dim(field)[1] == 144L, nrow(eq) == 18L)
nt <- 12L * p$horizon_years
start <- as.Date("2012-01-01")
source_month <- function(phase) (seq_len(nt)-1L + 12L*(phase-2012L)) %% 144L + 1L
paths <- list()
for (phase in c(2012,2018)) {
  for (response in c("benign","fishing","egg","juvenile","both")) {
    # Calendar phase has no effect if the profiles are unused.
    if (phase == 2018 && response %in% c("benign","fishing")) next
    values <- field[source_month(phase), , , drop = FALSE]
    hazard <- if (response == "benign") 0 else p$gillnet_mort_post2024
    mech <- if (response %in% c("fishing","benign")) "none" else response
    path <- baseline_path(ctx, values, mech, start, fishing = hazard)
    paths[[length(paths)+1L]] <- list(phase = phase, response = response, path = path)
  }
}
make_state <- function(x, l, stock) {
  pi <- x$pi
  share <- x$bundle$params$egg_depth_deep_share
  fish <- outer(pi, stock[l$free])
  eggs <- outer(pi, stock[l$eggs])
  mature <- unlist(lapply(l$s[c("female","male")], function(s)
    s$p_mature[(seq_len(x$n)-1L) %/% 12L + 1L]), use.names = FALSE)
  m <- sweep(fish, 2, mature, "*")
  list(date = start, fish = fish, mature = m, marked = m,
       upper = eggs*(1-share), deep = eggs*share)
}

ans <- list()
for (i in seq_len(nrow(eq))) {
  z <- eq[i, ]
  l <- baseline_life(b, z$cap, z$maturity, z$mortality, z$level)
  dd <- baseline_feedback(z$curve, z$locus, K, l$r0)
  stock <- baseline_equilibrium(l, dd)
  changed <- b
  changed$params$egg_hatch_surv_benign <- l$H
  x <- .build_v1_static_context(changed, ctx$forcing, maturity_col = z$maturity)
  stopifnot(abs(x$mlt$R0-z$R0) < 1e-9, x$tau == ctx$tau,
            identical(x$p_disp, ctx$p_disp), all(abs(x$pi-ctx$pi) < 1e-10))
  for (ratio in c(.5, 1)) {
    initial <- make_state(x, l, ratio*stock)
    for (a in paths) {
      current <- baseline_project(x, initial, a$path, dd)$trace
      years <- 0:p$horizon_years
      annual <- current[1L + 12L*years, ]
      fraction <- data.frame(free = annual$living/K, mature_f = annual$females/z$mature_f,
                             eggs = annual$n_capsules/z$eggs)
      if (a$response == "benign") {
        expected <- if (ratio == .5) as.matrix(ref[ref$id == z$id, names(fraction)]) else 1
        stopifnot(max(abs(as.matrix(fraction)-expected)) < 1e-9)
      }
      # Test exact homogeneity at one off-equilibrium, variable dose path
      # for every combination of maturity, productivity and feedback.
      if (ratio == .5 && a$response == "both" && a$phase == 2012) {
        k <- 6.25
        y <- make_state(x, l, ratio*stock*k)
        alt <- baseline_feedback(z$curve, z$locus, K*k, l$r0)
        alt_trace <- baseline_project(x, y, a$path, alt)$trace
        columns <- setdiff(names(current), c("date","D"))
        stopifnot(max(abs(as.matrix(current[columns] - alt_trace[columns]/k))) < 1e-8,
                  max(abs(current$D[-1] - alt_trace$D[-1])) < 1e-10)
      }
      keep <- years %in% c(0, 1, 5, 10, 12, 24, 27)
      ans[[length(ans)+1L]] <- data.frame(id = z$id, initial = ratio,
        first_profile_year = a$phase, response = a$response, year = years[keep], fraction[keep, ])
    }
  }
}
summary <- do.call(rbind, ans)
stopifnot(nrow(summary) == 2016, all(summary$free > 0), all(summary$mature_f > 0))
baseline_table(summary, "regulated-stress", write)
