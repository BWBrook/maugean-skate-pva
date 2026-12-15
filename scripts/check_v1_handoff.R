#!/usr/bin/env Rscript
# Standalone audit of the mapping, rounding, calendars and native
# prospective builder. No policy comparison, forecast or refitting.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
v1_lock_check()
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(90542L)
ctx <- v1_context()
cases <- v1_handoff_cases(ctx)
ref <- read.csv("docs/evidence/v1-handoff/design.csv")
stopifnot(isTRUE(all.equal(cases,ref,check.attributes=FALSE)))
expect_error <- function(expr,pattern="") {
  x <- tryCatch({force(expr); NULL},error=conditionMessage)
  stopifnot(is.character(x),grepl(pattern,x,fixed=TRUE))
}
expect_error(v1_history_key("H0",0,3))
expect_error(v1_history_key("HE",0,4))
expect_error(v1_history_key("HJ",0,7,juv_half=Inf))
expect_error(v1_history_key("HM",0,7,excess=.3))
expect_error(v1_history_key("HX",0,7,egg_half=30,pulse=2))
expect_error(v1_history_key("HA",0:1,7))
# This is a fixed-matrix binding constraint, not a barrier to dynamic
# movement through the native destination callback. See V25-06.
Z <- c("A", "B")
P <- matrix(c(0.8, 0.2, 0.1, 0.9), 2, byrow = TRUE,
            dimnames = list(Z, Z))
m <- OpenPVA::pva_model(
  init = OpenPVA::pva_population(sex = "F", age = 1L, patch_id = "A"),
  fields = list(patch_id = "A"), globals = list(P = P), n_steps = 1L
) |>
  OpenPVA::step_dispersal(transition = ~P, field = "patch_id")
expect_error(OpenPVA::compile_scenario(m, n_runs = 1L, seed = 123L),
             "must depend on parameters only")

for (i in c(1L,3L,8L,10L)) {
  h <- v1_handoff_history(ctx,cases[i,])
  x <- h$ctx
  v <- v1_boundary_state(h,"2026-01-01")
  stopifnot(v$index==length(h$dates),v$error<1e-10,
            all(0:6 %in% v$eggs$elapsed_months[v$eggs$mass>0]),
            abs(x$mlt$R0-1)<1e-10 || !h$key$replacement)
  expect_error(v1_handoff_path(h,c(1,3)))
  expect_error(v1_handoff_setup(h,"2025-02-01"))
  expect_error(v1_boundary_state(h,"2026-02-01"))
  expect_error(v1_boundary_state(h,"2025-01-02"))
  expect_error(v1_seasonal_fixture(h,"2026-01-01",401,23),"1 November")
  expect_error(v1_handoff_draw(v,x$schedule,1.5,50))

  # Independently tabulate systematic draws against the joint state.
  n <- 401L
  seed <- .Random.seed
  y <- v1_handoff_draw(v,x$schedule,n,111L+i)
  stopifnot(identical(.Random.seed,seed),
            identical(y,v1_handoff_draw(v,x$schedule,n,111L+i)))
  id <- function(z,keys) do.call(paste,as.list(z[keys]))
  check <- function(obs,cells,keys) {
    counts <- id(cells,keys)
    at <- match(id(obs,keys),counts)
    expected <- n*cells$mass/v$free
    stopifnot(!anyDuplicated(counts),!anyNA(at),all(expected[at]>0),
              max(abs(tabulate(at,length(counts))-expected))<1+1e-9)
    # Integrate over origins. Evaluate the actual integer-count function
    # once per positive-width interval between adjacent discontinuities.
    end <- cumsum(cells$mass)*(n/v$free)
    cut <- sort(unique(c(0,1,ceiling(end)-end)))
    weight <- diff(cut)
    total <- numeric(length(end))
    for (j in which(weight>0))
      total <- total+weight[j]*v1_round_counts(cells$mass,n/v$free,cut[j]+weight[j]/2)
    stopifnot(max(abs(total-expected))<1e-9)
  }
  check(y$population,v$population,c("patch_id","sex","age_months","mature"))
  check(y$capsules,v$eggs,c("patch_id","elapsed_months","depth_stratum"))
  stopifnot(all(is.na(y$capsules$dam_id)),
            all(y$capsules$lay_time== -1L-y$capsules$elapsed_months))

  # Start only the legacy builder on its actual November boundary.
  for (mode in c("benign","O4")) {
    m <- v1_seasonal_fixture(h,"2025-11-01",n,908L+i,mode)
    init <- m$init
    replay <- function() OpenPVA::run_scenario(OpenPVA::compile_scenario(
      m,n_runs=1L,seed=760013L+i))
    fit <- replay()
    c <- fit$census
    caps <- verify_capsule_accounting(fit,init_n_capsules=m$globals$n_capsules)
    stopifnot(nrow(c)==13L,identical(c,replay()$census),all(c$n_bathurst==0),
              all(OpenPVA::summarise_accounting(fit)$reconciled),
              nrow(caps)==12L,all(caps$reconciled),all(c$n_capsules[-1]==caps$after_ovi),
              c$n_alive[1]==n,c$n_capsules[1]==length(m$globals$capsules$elapsed_months),
              c$n_age0[1]==sum(init$age_months<12L),c$n_female[1]==sum(init$sex=="F"),
              c$n_mature_f[1]==sum(init$mature & init$sex=="F"),
              c$n_wha[1]==sum(init$patch_id=="MH_WHA"))
  }
}
cat("Boundary, rounding, dated inputs and eight replicated November starts passed.\n")
