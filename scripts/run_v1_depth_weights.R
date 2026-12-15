#!/usr/bin/env Rscript
# Exploratory HJ control. Design committed with the first grid a9270b9.
# Run with --check to verify the published tables and selected doses.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
source("R/v1_handoff.R")
source("R/v1_oxygen.R")
source("R/v1_exposure.R")
source("R/v1_exposure_summary.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
check <- "--check" %in% args
stopifnot(!quick || !check,all(grepl("^--(workers=[0-9]+|quick|check)$",args)))
v1_lock_check()
ctx <- v1_context()
keys <- subset(v1_exposure_rows(),hyp=="HJ")
design <- v1_exposure_fields(ctx)
panels <- c(original="F00",fixed="F63",narrow="narrow")
contexts <- list(ctx,v1_replacement(ctx))
root <- file.path(.v1_exposure_root,"sensitivity")
previous <- read.csv(file.path(.v1_exposure_root,"population.csv"))
if (quick) keys <- subset(keys,juv_half==25 & replacement==0)
jobs <- expand.grid(row=seq_len(nrow(keys)),panel=names(panels),
                    mid_weight=c(.65,.50,.35),stringsAsFactors=FALSE)
info <- data.frame(keys[jobs$row,c("component","state","juv_half","replacement")],
                   jobs[c("panel","mid_weight")],row.names=NULL)
one <- function(i) {
  row <- keys[jobs$row[i],]
  ctx <- contexts[[row$replacement+1L]]
  a <- design$fields[[panels[jobs$panel[i]]]]
  v1_hj_depth(ctx,row,a,design$at,jobs$mid_weight[i])
}
dest <- if (quick) "outputs/v1_depth_quick" else "outputs/v1_depth"
if (!check) {
  output <- v1_map(seq_len(nrow(jobs)),one,workers)
  for (ids in split(seq_len(nrow(jobs)),jobs$row)) {
    init <- do.call(rbind,lapply(output[ids],"[[","init"))
    stopifnot(all(t(init)==init[1,]))
  }
  for (i in which(!duplicated(jobs$mid_weight))) stopifnot(identical(output[[i]],one(i)))
  counts <- data.frame(info,do.call(rbind,lapply(output,"[[","y")),row.names=NULL)
} else {
  counts <- read.csv(file.path(root,"depth-counts.csv"))
  stopifnot(nrow(counts)==270L,ncol(counts)==19L,all(counts[names(info)]==info))
}
tag <- function(x,f) paste(x$component,x$state,f)
ref <- counts$mid_weight==.65
index <- match(tag(counts,counts$panel),tag(previous,previous$field))
stopifnot(!anyNA(index),max(abs(counts$baseline[ref]-previous$mature[index[ref]]))<1e-9)
stats <- v1_hj_seasons(counts)
stopifnot(nrow(stats)==3*nrow(counts),all(is.finite(stats$gap)))
if (check) {
  tab <- read.csv(file.path(root,"depth-seasons.csv"))
  stopifnot(identical(names(tab),names(stats)),isTRUE(all.equal(tab,stats,tol=1e-9,check.attributes=FALSE)))
  # The best cell across zones need not represent the seasonal
  # comparison at any particular zone. Check both statements directly.
  column <- function(prefix,zone,season) counts[[paste(prefix,zone,season,sep="_")]]
  signed <- function(zone,season) {
    5*(log(column("p",zone,season))-log(column("m",zone,season)))
  }
  warm <- sapply(.v1_hj_zones,signed,season="warm")
  cool <- sapply(.v1_hj_zones,signed,season="cool")
  sym <- subset(stats,response=="symmetric")
  stopifnot(max(abs(apply(warm,1,max)-apply(cool,1,max)-sym$gap))<1e-10,
            all(stats$gap>0),all(colSums(cool>warm)==c(13L,28L,45L)))
  print(colSums(cool>warm))
  n_changed <- function(id) sum(tapply(sym$warm_zone,id,function(z) length(unique(z))>1L))
  history <- paste(sym$component,sym$state)
  stopifnot(n_changed(history)==20L,n_changed(paste(history,sym$panel))==39L)
  # An independent equivalent input sets both layers to the blended value
  # for each month. Use the forcing array and rebuild all derived variables.
  # These cases include every panel, weight and productivity setting.
  err <- 0
  for (i in which(counts$juv_half==25)) {
    d <- counts[i,]
    f <- ctx$forcing
    when <- which(f$year>=2014L & f$year<=2023L)
    a <- design$fields[[panels[d$panel]]]
    u <- d$mid_weight*a[,,1]+(1-d$mid_weight)*a[,,2]
    for (case in c("baseline","p_WHA_warm","m_TH_cool")) {
      q <- u
      warm <- f$month[when]<5L | f$month[when]>10L
      if (case=="p_WHA_warm") q[warm,3] <- u[warm,3]+2
      if (case=="m_TH_cool") q[!warm,1] <- u[!warm,1]-2
      f$do_pct[when,,2] <- f$do_pct[when,,3] <- q
      mod <- .build_v1_static_context(contexts[[1L+d$replacement]]$bundle,f)
      h <- v1_project(mod,juv_half=25,trace=TRUE)$history
      start <- h[f$year==2013L & f$month==12L,"free"]
      end <- h[f$year==2023L & f$month==12L,"mat"]
      err <- max(err,abs(1000*end/start-d[[case]]))
    }
  }
  stopifnot(err<1e-9)
  message("54 separate blended-input replays passed. Max error ",signif(err,4))
} else {
  dir.create(dest,showWarnings=FALSE,recursive=TRUE)
  record <- function(dat,name) {
    write.csv(dat,file.path(dest,name),row.names=FALSE)
    ref <- file.path(root,name)
    if (!file.exists(ref)) return(invisible(NULL))
    expected <- read.csv(ref)
    if (quick) expected <- subset(expected,juv_half==25 & replacement==0)
    stopifnot(identical(names(expected),names(dat)),
              isTRUE(all.equal(expected,dat,tolerance=1e-9,check.attributes=FALSE)))
  }
  record(counts,"depth-counts.csv")
  record(stats,"depth-seasons.csv")
}
print(with(stats,table(response,mid_weight,season)))
print(aggregate(gap~response+mid_weight,stats,range),digits=4,row.names=FALSE)
cat(nrow(counts)*13L,"endpoint counts. Matched baseline, monotonicity and sealed inputs verified.\n")
