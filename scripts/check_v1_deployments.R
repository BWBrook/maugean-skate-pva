#!/usr/bin/env Rscript
# Prospective input checks for public, anonymised monitoring data.
# Never read deployment records automatically. Direct execution exercises
# synthetic fixtures only. Positive and zero-catch sets are equally important.
source("R/v1_effort.R")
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
  support <- v1_effort_support(sets,expected$year)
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
  list(annual=annual,difference=diff,consistent=all(ok) && all(support$by_year$outside_core==0),
       filtered=filtered,support=support)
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
  stopifnot(z$consistent,all(z$annual$zero==2L),
            z$filtered["exact600"]==2L,z$filtered["lt600"]==2L,
            !run(a[-1,])$consistent,
            identical(run(a[10:1,],b[8:1,])$annual,z$annual),
            fail(run(rbind(a,a[1,]))),fail(run(fish=rbind(b,b[1,]))),
            fail(run(fish=b[-1,])),fail(run(fish=transform(b,set_id="orphan"))),
            fail(run(transform(a,soak_hours=0))),
            fail(run(transform(a,exclusion=""))),
            fail(run(fish=transform(b,in_histogram=TRUE))),
            !run(ref=transform(expected,mean_soak=1))$consistent)
  # First analyse effort alone. Four summer sets in a cell with
  # overlapping ranges, two within the interval, no exact durations.
  effort <- a[setdiff(names(a),c("catch","exclusion"))]
  margins <- v1_effort_margins(effort[c("year","soak_hours","included")])
  stopifnot(identical(margins,v1_effort_margins(a)),nrow(margins)==6L,
            identical(margins$unusable,c(1L,0L,1L,1L,0L,1L)),
            all(is.na(margins$hours[margins$group=="excluded"])),
            all(margins$at_least_1h[margins$group=="included"]==4L),
            abs(margins$capped_111m[2]-4.85)<1e-10,
            abs(margins$capped_93m[5]-6.15)<1e-10,
            margins$over_2h[2]==0,margins$over_2h[5]==1)
  support <- v1_effort_support(effort)
  m <- support$by_year
  stopifnot(identical(support,z$support),all(m$included==4),all(m$shared_stratum==4),
            all(m$in_range==1),all(m$represented==1),all(m$exact==0),
            all(support$overlap$within_trip==0),any(support$overlap$time_contrasts>0),
            sum(v1_effort_support(effort,time="month")$by_year$in_range)==0,
            fail(v1_effort_support(effort,2001:2003)),
            fail(v1_effort_support(transform(effort,month=1.2))),
            fail(v1_effort_support(transform(effort,soak_hours=Inf))),
            fail(v1_effort_support(transform(effort,year=as.character(year)))))
  # A nonempty intersection need not contain sets from every year.
  b2 <- effort[1:2,]
  b2$year <- 2003
  b2$set_id <- c("third1","third2")
  b2$soak_hours <- c(1,3)
  three <- rbind(effort,b2)
  h3 <- v1_effort_support(three)
  stopifnot(sum(h3$by_year$in_range)==2,all(h3$by_year$represented==0),
            isTRUE(all.equal(support,v1_effort_support(three,2001:2002))))
  b2$soak_hours[2] <- 2
  effort$soak_hours[6] <- 2
  exact <- v1_effort_support(rbind(effort,b2))
  stopifnot(all(exact$by_year$exact==1),all(exact$per_set$nearest_ratio[exact$per_set$exact]==1))
  # A pooled margin cannot silently certify an unknown location.
  unknown <- a
  unknown$zone[1] <- "other"
  stopifnot(!run(unknown)$consistent,sum(run(unknown)$support$by_year$outside_core)==1)
  # Check the nearest durations by exhaustive search over six years.
  # Differing gear and depth labels could collide when joined with dots.
  grid <- expand.grid(index=1:12,year=t$year,group=1:2)
  grid <- transform(grid,set_id=seq_len(nrow(grid)),trip=(index+1)%/%2,
      month=6+index%%3,zone="TH",gear=ifelse(group==1,"a.b","a"),
      depth_band=ifelse(group==1,"c","b.c"),included=TRUE,
      soak_hours=1+((year*index+7*group)%%29)/10)
  design <- v1_effort_support(grid)
  ratio <- vapply(seq_len(nrow(grid)),function(i) {
    h <- grid$soak_hours[i]
    max(vapply(t$year,function(yr) {
      d <- grid$soak_hours[grid$group==grid$group[i] & grid$year==yr]
      min(pmax(h/d,d/h))
    },numeric(1)))
  },numeric(1))
  bymonth <- v1_effort_support(grid,time="month")
  stopifnot(nrow(design$overlap)==2,nrow(bymonth$overlap)==6,
            all(design$overlap$within_trip>0),all(design$per_set$nearest_ratio==ratio),
            all(bymonth$per_set$nearest_ratio>=ratio),
            all(bymonth$by_year$represented<=design$by_year$represented),
            identical(design$per_set$exact,ratio==1))
  cat("Published margins and synthetic deployment checks passed\n")
}
