# Same 144 monthly profiles in each permutation. This is a sensitivity to
# the order of a fixed series, with no probability model for future years.
source("scripts/baseline_setup.R")
source("R/baseline_oxygen.R")
source("R/baseline_projection.R")
source("R/baseline_renewal.R")
write <- baseline_arg()
ctx <- baseline_context()
f <- baseline_panels(ctx)$direct
nt <- dim(f)[1]
ny <- nt %/% 12L
month <- (seq_len(nt)-1L) %% 12L + 1L
idx <- matrix(seq_len(nt), 12L, ny)
original <- baseline_path(ctx, f, "both")
stopifnot(nt == 144L, identical(month, rep(1:12, ny)))
# All time variation is confined to the five survival fields here.
stopifnot(all(vapply(original, function(s)
  identical(s$transition, original[[1]]$transition) &&
    identical(s$adult_mult, original[[1]]$adult_mult), logical(1))))
average <- f[1:12, , ]
avg_rate <- original[1:12]
for (m in 1:12) {
  average[m, , ] <- apply(f[month == m, , ], 2:3, mean)
  for (nm in c("egg_surv_month_shallow", "egg_surv_month_deep",
               "juv_surv_th", "juv_surv_sb", "juv_surv_wha")) {
    avg_rate[[m]][[nm]] <- Reduce("+", lapply(original[month == m], "[[", nm)) / ny
  }
}
avg_profile <- baseline_path(ctx, average, "both")
threshold <- function(path, check = FALSE) {
  a <- baseline_nextgen(ctx, path)
  if (check) baseline_periodic_check(ctx, path, ctx$bundle$params$egg_depth_deep_share, a)
  a$yield
}
actual <- threshold(original, TRUE)
mean_oxygen <- threshold(avg_profile, TRUE)
mean_rate <- threshold(avg_rate, TRUE)
ref <- subset(read.csv(file.path(baseline_dir, "renewal.csv")), panel == "direct" &
              scenario == "reference" & response == "both")
stopifnot(abs(actual - ref$yield_star[ref$series == "chronological"]) < 1e-10,
          abs(mean_oxygen - ref$yield_star[ref$series == "monthly_means"]) < 1e-10)
# For pair i, a common January permutation. Draw independent permutations
# for the remaining months only in the calendar-month rearrangement.
pair <- function(i) {
  seed <- 173400L + i
  years <- .with_isolated_rng(seed, replicate(12L, sample.int(ny)))
  whole <- as.vector(idx[, years[,1]])
  shuffled <- (as.vector(t(years))-1L)*12L + month
  stopifnot(identical(whole[month == 1L], shuffled[month == 1L]))
  perm <- function(order) {
    stopifnot(identical(sort(order), seq_len(nt)), identical(month[order], month))
    path <- original[order]
    names(path) <- names(original)
    if (i == 1L) stopifnot(identical(path, baseline_path(ctx, f[order, , ], "both")))
    threshold(path, check = i == 1L)
  }
  data.frame(pair = i, seed, whole = perm(whole), shuffled = perm(shuffled))
}
z <- do.call(rbind, lapply(seq_len(64L), pair))
baseline_table(z, "permutations", write)
record <- function(control, value) {
  mcse <- sd(value)/sqrt(length(value))
  data.frame(control, n = length(value), mean = mean(value), sd = sd(value), mcse,
             minimum = min(value), maximum = max(value))
}
rows <- rbind(record("observed_order", actual), record("monthly_mean_oxygen", mean_oxygen),
  record("monthly_mean_rate", mean_rate), record("whole", z$whole),
  record("shuffled", z$shuffled), record("whole_minus_shuffled", z$whole-z$shuffled))
print(rows, digits = 6, row.names = FALSE)
baseline_table(rows, "order", write)
