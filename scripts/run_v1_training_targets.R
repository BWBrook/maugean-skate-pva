#!/usr/bin/env Rscript
# A diagnostic between the two locks. Transform the already sealed training
# mass onto the predeclared demographic quantities without a survey refit.
# Only the training inputs and the forecast RDS are needed.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
workers <- v1_workers(commandArgs(trailingOnly=TRUE))
v1_lock_check()
ctx <- v1_context()
d <- v1_input(ctx,full=FALSE)
root <- "outputs/v1_hindcast"
obj <- readRDS(file.path(root,"forecast.rds"))
stopifnot(identical(obj$stamp,v1_code_stamp(d)),identical(obj$settings,v1_settings(ctx)))
run <- obj$run
design <- run$design
pieces <- v1_map(seq_len(nrow(design)),function(i) {
  z <- design[i,]
  x <- v1_timing(ctx,z$calendar)
  lib <- v1_analysis_library(x,z$hyp,window_end=z$window)
  a <- run$pieces[[i]]$training_mass
  tag <- v1_tag_mass(lib,d$tel)
  ll <- a$size+a$counts+tag
  stopifnot(length(ll)==z$structural_nodes,abs(v1_logmean(ll)-z$log_ev)<1e-9)
  fit <- list(size=list(total=a$size),counts=list(total=a$counts),weights=v1_softmax(ll))
  list(target=v1_target_atoms(lib,fit))
},workers)
run$pieces <- pieces
atoms <- v1_atoms(run)
qs <- v1_freeze_summaries(ctx,atoms)
stopifnot(nrow(qs)==288L, nrow(atoms)==2160L)
dir.create(file.path(root,"training-targets"),showWarnings=FALSE)
write.csv(qs,file.path(root,"training-targets","summaries.csv"),row.names=FALSE)
saveRDS(atoms,file.path(root,"training-states.rds"))
cat("Transformed",nrow(design),"sealed training components to",nrow(qs),"demographic summaries\n")
