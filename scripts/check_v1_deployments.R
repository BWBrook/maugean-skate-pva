#!/usr/bin/env Rscript
# Prospective input checks for public, anonymised monitoring data.
# Never read deployment records automatically. Direct execution exercises
# synthetic fixtures only. Positive and zero-catch sets are equally important.
v1_set_targets <- function() {
  e <- read.csv("data/historical-survey-effort.csv")
  c <- read.csv("data/historical-observations.csv")
  stopifnot(identical(e$year,c$year))
  data.frame(year=c$year,sets=e$all_deployments_app1,
             filtered=e$cpue_deployments,mean_soak=e$mean_soak_hours,
             caught=c$spatial_catch_total,caught_filtered=c$cpue_catches,
             measured=c$length_sample_n,small=c$juveniles_lt600mm_n,
             wha=c$wha_n_fig8,th=c$th_n_fig8)
}

# The caller harmonises the project source to the two tables specified in
# the design note. Structural errors stop the check. A discrepancy with
# published margins is returned for reconciliation and never edits a row.
v1_check_deployments <- function(sets,fish,expected=v1_set_targets()) {
  required <- function(x,vars) {
    stopifnot(is.data.frame(x),nrow(x)>0,all(vars %in% names(x)),!anyDuplicated(names(x)))
  }
  required(sets,c("set_id","year","month","trip","zone","gear","depth_band",
                  "soak_hours","catch","included","exclusion"))
  required(fish,c("capture_id","set_id","sex","tl_mm","in_histogram"))
  present <- function(z) !is.na(z) & nzchar(trimws(as.character(z)))
  pos <- function(z) is.numeric(z) && all(is.finite(z) & z>0)
  stopifnot(!anyDuplicated(sets$set_id),!anyDuplicated(fish$capture_id),
            all(present(sets$set_id)),all(present(fish$capture_id)),
            all(fish$set_id %in% sets$set_id),!anyDuplicated(expected$year),
            setequal(sets$year,expected$year),is.logical(sets$included),!anyNA(sets$included),
            is.numeric(sets$catch),all(is.finite(sets$catch) & sets$catch>=0 &
              sets$catch==floor(sets$catch)),
            is.logical(fish$in_histogram),!anyNA(fish$in_histogram),
            all(fish$sex %in% c("F","M","U")),all(fish$sex[fish$in_histogram]!="U"),
            pos(fish$tl_mm[!is.na(fish$tl_mm)]),pos(fish$tl_mm[fish$in_histogram]),
            all(sets$zone %in% c("TH","SB","WHA","other","unknown")),
            all(sets$included==!present(sets$exclusion)))
  id <- match(fish$set_id,sets$set_id)
  stopifnot(all(tabulate(id,nrow(sets))==sets$catch))
  q <- sets[sets$included,]
  stopifnot(setequal(expected$year,q$year),all(q$month %in% 1:12),
            all(q$zone %in% c("TH","SB","WHA")),pos(q$soak_hours),
            all(present(q$trip)),all(present(q$depth_band)),all(present(q$gear)))
  q$season <- c("summer","autumn","winter","spring")[(q$month%%12)%/%3+1L]
  annual <- do.call(rbind,lapply(expected$year,function(y) {
    a <- sets[sets$year==y,]
    use <- a$included
    j <- sets$year[id]==y & fish$in_histogram
    data.frame(year=y,sets=nrow(a),filtered=sum(use),mean_soak=mean(a$soak_hours[use]),
               caught=sum(a$catch),caught_filtered=sum(a$catch[use]),
               measured=sum(j),small=sum(fish$tl_mm[j]<600),
               wha=sum(a$catch[a$zone=="WHA"]),th=sum(a$catch[a$zone=="TH"]),
               zero=sum(a$catch[use]==0),trips=length(unique(a$trip[use])))
  }))
  diff <- annual[names(expected)]-expected
  stopifnot(!anyNA(diff))
  # The printed mean uses a tenth of an hour. A 0.05 discrepancy can
  # arise at a rounding boundary, so retain the unrounded difference too.
  ok <- abs(as.matrix(diff))<1e-10
  ok[,"mean_soak"] <- abs(diff$mean_soak)<=.05+1e-10
  id_filtered <- sets$included[id]
  sex <- table(factor(fish$sex[id_filtered],levels=c("F","M","U")))
  tl <- fish$tl_mm[id_filtered]
  filtered <- c(female=unname(sex[1]),male=unname(sex[2]),unknown_sex=unname(sex[3]),
                lt600=sum(tl<600,na.rm=TRUE),ge600=sum(tl>=600,na.rm=TRUE),
                missing_tl=sum(is.na(tl)),exact600=sum(tl==600,na.rm=TRUE))
  strata <- c("zone","season","gear","depth_band")
  cells <- split(q,do.call(interaction,c(q[strata],list(drop=TRUE))))
  overlap <- do.call(rbind,lapply(cells,function(x) {
    byyear <- split(x$soak_hours,x$year)
    lo <- max(vapply(byyear,min,numeric(1)))
    hi <- min(vapply(byyear,max,numeric(1)))
    common <- length(byyear)==nrow(expected)
    data.frame(x[1,strata],years=length(byyear),sets=nrow(x),
               common=common,lower=lo,upper=hi,range_overlap=common && lo<=hi,
               time_contrasts=sum(vapply(byyear,function(z)
                 sum((log(z)-mean(log(z)))^2),numeric(1))))
  }))
  list(annual=annual,difference=diff,consistent=all(ok),filtered=filtered,
       overlap=overlap,matched_sets=sum(overlap$sets[overlap$range_overlap]))
}

if (sys.nframe()==0L) {
  t <- v1_set_targets()
  stopifnot(sum(t$filtered)==2167,sum(t$sets)==2235,sum(t$caught_filtered)==490,
            sum(t$caught)==497,sum(t$measured)==482,sum(t$small)==66)
  # Entirely invented design. Included summer and winter sets have common
  # support by season, but only summer overlaps in soak across the years.
  y <- c(2001,2002)
  a <- data.frame(set_id=paste0("s",1:10),year=rep(y,each=5),
                  month=rep(c(1,2,7,8,NA),2),trip=rep(1:5,2),zone="TH",
                  gear="g",depth_band="b",
                  soak_hours=c(1,2,1,1,NA,1.5,2.5,2,2,NA),
                  catch=rep(c(0L,1L,2L,0L,1L),2),
                  included=rep(c(TRUE,TRUE,TRUE,TRUE,FALSE),2),
                  exclusion=rep(c("","","","","missing_soak"),2))
  b <- data.frame(capture_id=paste0("c",1:8),set_id=rep(a$set_id,a$catch),
                  sex=rep(c("F","M","U","F"),2),tl_mm=rep(c(600,560,NA,620),2),
                  in_histogram=rep(c(TRUE,TRUE,FALSE,TRUE),2))
  expected <- data.frame(year=y,sets=5,filtered=4,mean_soak=c(1.3,2),
                         caught=4,caught_filtered=3,measured=3,small=1,wha=0,th=4)
  run <- function(sets=a,fish=b,ref=expected) v1_check_deployments(sets,fish,ref)
  z <- run()
  fail <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
  stopifnot(z$consistent,z$matched_sets==4L,all(z$annual$zero==2L),
            z$filtered["exact600"]==2L,z$filtered["lt600"]==2L,
            !run(a[-1,])$consistent,
            identical(run(a[10:1,],b[8:1,])$annual,z$annual),
            fail(run(rbind(a,a[1,]))),fail(run(fish=rbind(b,b[1,]))),
            fail(run(fish=b[-1,])),fail(run(fish=transform(b,set_id="orphan"))),
            fail(run(transform(a,soak_hours=0))),
            fail(run(transform(a,exclusion=""))),
            fail(run(fish=transform(b,in_histogram=TRUE))),
            !run(ref=transform(expected,mean_soak=1))$consistent)
  cat("Published margins and synthetic deployment checks passed\n")
}
