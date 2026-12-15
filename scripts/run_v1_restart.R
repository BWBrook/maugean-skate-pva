#!/usr/bin/env Rscript
# What changes if we replace the last historical state by a new stable
# population of the same size? No intervention or external data.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
stopifnot(all(grepl("^--(workers=|quick$)",args)))
v1_lock_check()
ctx <- v1_context()
s <- read.csv("docs/evidence/ckmr-freeze/state-probabilities.csv")
a <- subset(s,mapping=="all")
b <- subset(s,mapping=="gear")
stopifnot(nrow(a)==1080L,all(a$component==b$component & a$state==b$state),
          all(abs(a$posterior-b$posterior)<1e-14))
ix <- if (quick) which(!duplicated(a$hyp)) else seq_len(nrow(a))
contexts <- setNames(lapply(unique(a$calendar),function(s) v1_timing(ctx,s)),unique(a$calendar))
one <- function(i) {
  h <- v1_handoff_history(contexts[[a$calendar[i]]],a[i,])
  x <- h$ctx
  p <- x$bundle$params
  # Reproduce both mappings for this exact calendar and history, checking
  # the paired denominators before extracting the final distribution.
  error <- function(z) {
    comp <- v1_demographic_targets(h$p,z$mapping)
    max(abs(comp-as.numeric(z[names(comp)])))
  }
  check <- max(error(a[i,]),error(b[i,]))
  stopifnot(check<1e-8)
  v <- v1_boundary_state(h,"2026-01-01")
  f <- v$population
  age <- v$eggs$elapsed_months
  # As an additional inventory diagnostic, assume benign exposure through
  # hatch of the eggs already present. Eggs laid later are excluded.
  pending <- function(t) p$egg_hatch_surv_benign^((x$tau-t)/x$tau)
  start <- c(females=sum(f$mass[f$mature & f$sex=="F"]),
             young=sum(f$mass[f$age_months<48L]),
             wha=sum(f$mass[f$patch_id=="MH_WHA"]),
             eggs=sum(v$eggs$mass),potential_hatch=sum(v$eggs$mass*pending(age)))/v$free
  reset <- c(females=sum(x$mat0[,x$sex=="F"]),
             young=sum(x$init[,x$age<48L]),
             wha=sum(x$init[3,]),
             eggs=sum(x$egg0),potential_hatch=sum(colSums(x$egg0)*pending(0:(x$tau-1L))))/sum(x$init)
  stopifnot(all(is.finite(start)),all(is.finite(reset)),min(start,reset)>0)
  data.frame(component=a$component[i],state=a$state[i],schedule_error=h$visit_error,
             inventory_error=v$error,archive_error=check,t(start),t(setNames(reset,paste0("reset_",names(reset)))))
}
rows <- do.call(rbind,v1_map(ix,one,workers))
stopifnot(nrow(rows)==length(ix),!anyDuplicated(rows[1:2]))
# Calendar only changes the observation process. The history at equal
# free-swimmer scale must agree across all three time grids.
if (!quick) {
  u <- do.call(paste,a[c("hyp","egg_half","juv_half","move","excess","window","replacement")])
  stopifnot(all(table(u)==3L))
  r <- as.matrix(rows[6:15])
  stopifnot(max(abs(r-r[match(u,u),]))<1e-12)
}
root <- if (quick) "outputs/v1_restart_quick" else "outputs/v1_restart"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
write.csv(rows,file.path(root,"restart.csv"),row.names=FALSE)
cat(nrow(rows),"paired states reconstructed. Maximum discrepancies\n")
print(vapply(rows[3:5],max,numeric(1)))
