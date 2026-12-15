#!/usr/bin/env Rscript
# Verify public endpoint matrices, recompute the full experiment summaries
# and repeat selected perturbations directly through the original model.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
source("R/v1_oxygen.R")
source("R/v1_exposure.R")
source("R/v1_exposure_summary.R")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(args) || identical(args,"--export"))
export <- length(args)>0
v1_lock_check()
ctx <- v1_context()
keys <- v1_exposure_rows()
design <- v1_exposure_fields(ctx)
root <- file.path(.v1_exposure_root,"sensitivity")
if (export) dir.create(root,showWarnings=FALSE,recursive=TRUE)
file <- function(n) file.path(root,paste0(n,".csv"))
same <- function(x,y,tol=1e-9) {
  stopifnot(identical(names(x),names(y)),identical(dim(x),dim(y)),!anyNA(names(x)),
            isTRUE(all.equal(x,y,tolerance=tol,check.attributes=FALSE)))
}
get_table <- function(name) {
  path <- file(name)
  if (export) {
    src <- file.path("outputs","v1_exposure",basename(path))
    if (!file.exists(path)) stopifnot(file.copy(src,path))
    same(read.csv(src),read.csv(path))
  }
  read.csv(path)
}
save_table <- function(data,name) {
  path <- file(name)
  if (export && !file.exists(path)) write.csv(data,path,row.names=FALSE)
  same(data,read.csv(path))
}
meta <- get_table("fields")
same(meta,design$meta)
stopifnot(nrow(meta)==228L,!anyDuplicated(meta$code))
sampling <- v1_exposure_support(design)
save_table(sampling$steps,"support-changes")
save_table(sampling$spreads,"station-spreads")
groups <- lapply(unique(meta$group),function(g) {
  z <- get_table(g)
  stopifnot(nrow(z)==nrow(keys),all(z[1:2]==keys[1:2]),
            identical(names(z)[-(1:2)],meta$code[meta$group==g]))
  as.matrix(z[,-(1:2)])
})
y <- do.call(cbind,groups)
stopifnot(length(y)==82080L,all(is.finite(y)),min(y)>0,
          identical(colnames(y),names(design$fields)))
# No differences between the two deep Swan Basin inputs in this period.
stopifnot(max(abs(design$fields$F00[,2,2]-design$fields$F63[,2,2]))<1e-12)
for (i in 0:63) if (bitwAnd(i,16)==0)
  stopifnot(max(abs(y[,i+1L]-y[,i+17L]))<1e-10)
old <- read.csv(file.path(.v1_exposure_root,"population.csv"))
for (name in .v1_bases) {
  z <- old[old$field==name,]
  col <- switch(name,original="F00",fixed="F63",narrow="narrow")
  stopifnot(all(z[1:2]==keys[1:2]),max(abs(z$mature-y[,col]))<1e-9)
}
# Ensure that changing the sign reproduces the same perturbation mask
# with opposite increments and the same support across backgrounds.
base <- c(original="F00",fixed="F63",narrow="narrow")
for (size in c(2L,5L)) {
  ref <- NULL
  for (panel in names(base)) {
    delta <- function(sign) {
      at <- meta$size==size & meta$background==panel & meta$direction==sign
      lapply(design$fields[at],function(x) x-design$fields[[base[panel]]])
    }
    plus <- delta(1)
    minus <- delta(-1)
    if (is.null(ref)) ref <- plus
    for (i in seq_len(13L)) stopifnot(max(abs(plus[[i]]+minus[[i]]),
                                   abs(plus[[i]]-ref[[i]]))<1e-10)
    stopifnot(max(abs(Reduce("+",plus[1:12])-plus[[13]]))<1e-10,
              abs(sum(plus[[13]])-(size*720-if (size==5L) 3.55 else 0))<1e-9)
  }
}
# Use calendar dates and cumulative maturity reported directly by V1.
# Deliberately bypass the matrix runner's state extraction.
choices <- list(
  HE=list(which(keys$hyp=="HE" & keys$replacement==1)[4],c("F04","F32","o5m03","f2p12")),
  HJ=list(which(keys$juv_half==25 & keys$replacement==0),c("paired","th3","o2m08","n5p13")),
  HX=list(which(keys$hyp=="HX" & keys$window==7 & keys$replacement==1)[18],c("F36","n5m12","f2m13")),
  HM=list(which(keys$hyp=="HM")[6],c("F63","f5p07")))
err <- 0
for (g in choices) {
  i <- g[[1]]
  row <- keys[i,]
  for (name in g[[2]]) {
    f <- ctx$forcing
    months <- match(dimnames(design$fields[[name]])[[1]],format(f$dates,"%Y-%m"))
    f$do_pct[months,,2:3] <- design$fields[[name]]
    h <- v1_handoff_history(.build_v1_static_context(ctx$bundle,f),row)
    z <- v1_boundary_state(h,"2024-01-01")$population
    n <- 1000*sum(z$mass[z$mature])/v1_boundary_state(h,"2014-01-01")$free
    err <- max(err,abs(n-y[i,name]))
  }
}
stopifnot(err<1e-9)
# Both the physical site selection and the nonlinear layer response
# are retained. Large files of replicate trajectories are unnecessary.
for (unit in c("log","count")) {
  parts <- v1_exposure_layers(y,keys,unit)
  agg <- v1_exposure_aggregation(y,keys,unit)
  stopifnot(max(abs(parts$SB_deep))<1e-10,
            max(abs(parts$total-agg$broad),abs(parts$WHA_only-agg$wha_only))<1e-10)
  save_table(parts,paste0("layers-",unit))
  save_table(agg,paste0("sampling-",unit))
}
grid <- v1_exposure_grid(y,keys,design)
envelope <- v1_exposure_envelopes(grid)
save_table(grid,"leading")
save_table(envelope,"ranges")
stopifnot(nrow(grid)==2160L,nrow(envelope)==84L)
# Check every reported maximum directly from paired endpoints. The
# symmetric log difference cancels the unperturbed denominator.
for (panel in names(base)) for (size in c(2L,5L)) {
  q <- grid[grid$panel==panel & grid$size==size,]
  stopifnot(identical(q$component,keys$component),identical(q$state,keys$state))
  prefix <- paste0(substr(panel,1,1),size)
  cells <- c(paste0(.v1_cells,"_warm"),paste0(.v1_cells,"_cool"))
  endpoints <- function(sign) y[,paste0(prefix,sign,sprintf("%02d",1:12))]
  p <- endpoints("p")
  m <- endpoints("m")
  z <- 5*(log(p)-log(m))
  big <- apply(z,1,max)
  keep <- which(q$leader!="none")
  at <- cbind(keep,match(q$leader[keep],cells))
  stopifnot(max(abs(q$symmetric-big))<1e-9,
    max(abs(q$reference-y[,base[panel]]))<1e-10,
    # This particular grid has a unique maximum wherever there is a response.
    all(rowSums(abs(z-big)<1e-10)[keep]==1L),
    max(abs(z[at]-big[keep]))<1e-10,
    max(abs(q$plus_count[keep]-p[at]+q$reference[keep]))<1e-9,
    max(abs(q$minus_count[keep]-m[at]+q$reference[keep]))<1e-9)
  # The larger mid-layer coefficient in HJ makes a common shift
  # at least as influential there as at depth in the same season.
  mid <- c(1:3,7:9)
  stopifnot(all(z[q$hyp=="HJ",mid]>=z[q$hyp=="HJ",mid+3L]-1e-10))
}
print(subset(envelope,size==5 & replacement==0,
   select=c(hyp,panel,leaders,min_response,max_response,max_asymmetry,max_relative)),
   row.names=FALSE,digits=3)
cat("All 82080 endpoints, simultaneous shifts, 720-order checks and 13 direct replays passed. Max replay error",
    format(err,digits=3),"\n")
