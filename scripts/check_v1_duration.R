#!/usr/bin/env Rscript
# No raw deployment records or models needed. The reported bounds are
# deterministic consequences of public margins and shape restrictions.
source("R/v1_duration.R")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(args) || identical(args,"--export"))
export <- length(args)>0
t <- v1_duration_tables()
t$summary_request <- v1_duration_summary_request()
t$minimum <- v1_duration_minima()
x <- t$margins
z <- t$contrasts
b <- t$bounds
prior <- read.csv("docs/evidence/v1-diagnostics/seasonal-ratios.csv")
j <- match(paste(z$earlier,z$later),paste(prior$from,prior$to))
stopifnot(nrow(b)==180L,nrow(z)==15L,!anyNA(j),!anyDuplicated(j),
          all(table(b$case,b$shape)==15L),all(b$upper>=b$lower),min(b$lower)>0,
          max(abs(z$per_hour-prior$ratio_per_net_hour[j]),
              abs(z$per_set-prior$ratio_per_net[j]))<1e-10,
          max(abs(z$sqrt_of_mean^2-z$per_hour*z$per_set))<1e-10,
          sum(x$n)==2167L,sum(x$catches)==490L,sum(x$dropped)==68L,
          sum(x$net_other)==47L,sum(x$catch_difference)==7L)
minimum_long <- function(hours) ceiling(x$n[1]*(hours-2)/(5.5-2))
stopifnot(minimum_long(x$lo[1])==61,minimum_long(x$hours[1])==66)
hrs <- function(k) (k*5.5+(x$n[1]-k)*2)/x$n[1]
stopifnot(hrs(60)<x$lo[1],hrs(61)>x$lo[1],hrs(61)<x$hi[1])

# Concentrate a given amount of time by filling deployments sequentially.
# This construction uses no quotient or remainder formula.
fill <- function(n,total,cap) {
  if (is.infinite(cap)) return(c(total,rep(0,n-1)))
  pmin(cap,pmax(0,total-(seq_len(n)-1L)*cap))
}
# Compare all four lower and upper limits with actual vectors of durations.
# The continuous responses evaluate their limits at zero. For a constant
# response to positive time all sets count, even at the limit.
bound <- function(first,second,case,shape) {
  cap <- if (case=="mean_only") Inf else if (case=="split" && first$year>2014) 2 else 5.5
  d <- fill(first$n,first$n*first$lo,cap)
  h <- rep(second$hi,second$n)
  f <- switch(shape,concave=function(u) pmin(u,second$hi),
    constant=function(u) rep(1,length(u)),sqrt=sqrt,linear=identity)
  stopifnot(abs(mean(d)-first$lo)<1e-9)
  second$catches*sum(f(d))/(first$catches*sum(f(h)))
}
for (i in seq_len(nrow(b))) {
  a1 <- x[x$year==b$earlier[i],]
  a2 <- x[x$year==b$later[i],]
  expected <- c(bound(a1,a2,b$case[i],b$shape[i]),1/bound(a2,a1,b$case[i],b$shape[i]))
  stopifnot(max(abs(expected/c(b$lower[i],b$upper[i])-1))<1e-10)
}
for (case in .v1_duration_cases) {
  envelope <- b[b$case==case & b$shape=="concave",]
  for (shape in .v1_duration_shapes) {
    v <- b[b$case==case & b$shape==shape,]
    stopifnot(all(envelope$lower<=v$lower+1e-10),all(envelope$upper>=v$upper-1e-10))
  }
}

# Independently bisect the threshold using the full duration vectors.
# Find the first cap that can reach equality in the closure.
search_limit <- function(low,high) {
  total <- low$n*low$lo
  at <- function(cap) {
    durations <- fill(low$n,total,cap)
    high$catches*sum(pmin(durations,high$hi))/(low$catches*high$n*high$hi)
  }
  left <- low$lo
  right <- total
  if (at(left)<=1+1e-13) return(NA_real_)
  if (at(right)>1+1e-13) return(Inf)
  for (i in 1:65) {
    mid <- mean(c(left,right))
    if (at(mid)>1+1e-13) left <- mid else right <- mid
  }
  right
}
check_limit <- function(q,inputs) {
  found <- vapply(seq_len(nrow(q)),function(i) {
    search_limit(inputs[inputs$year==q$low_year[i],],inputs[inputs$year==q$high_year[i],])
  },numeric(1))
  stopifnot(isTRUE(all.equal(found,q$threshold,tolerance=1e-10)))
}
check_limit(z,x)
# A deliberately impossible example and an integer plateau.
test <- data.frame(year=1:3,n=c(6,4,4),lo=1.5,hi=1.5,hours=1.5,catches=c(1,8,2))
fake <- rbind(v1_duration_threshold(test[1,],test[2,]),
              v1_duration_threshold(test[1,],test[3,]))
stopifnot(identical(fake$status,c("impossible","requires_spread")),
          fake$threshold[2]==4.5)
check_limit(fake,test)

# Exhaust all allocations across three deployments drawn from 0:4,
# and all nonzero integer nonincreasing slopes in 0:3. Each attainable
# total is paired with a later year of three equal sets, 1 to 4 h each.
# Zero durations denote limits. The computed minimum must be attained
# within the finite grid because the capped linear curve is in the grid.
alloc <- as.matrix(expand.grid(rep(list(0:4),3L)))
slopes <- as.matrix(expand.grid(rep(list(0:3),4L)))
slopes <- slopes[apply(slopes,1,function(s) s[1]>0 && all(diff(s)<=0)),]
curves <- cbind(0,t(apply(slopes,1,cumsum)))
values <- Reduce("+",lapply(1:3,function(i) curves[,1L+alloc[,i]]))/3
err <- 0
for (s in 1:12) for (ref in 1:4) {
  lhs <- min(values[,rowSums(alloc)==s,drop=FALSE]/curves[,ref+1])
  rhs <- v1_duration_floor(3,s/3,4,ref,"concave")
  err <- max(err,abs(lhs-rhs))
}
stopifnot(err<1e-10)

# For arbitrary observed duration vectors, compare against a brute
# force enumeration over the same curves. The knot method uses no grid.
known <- alloc[rowSums(alloc==0)==0,,drop=FALSE]
opportunity <- Reduce("+",lapply(1:3,function(i) curves[,1L+known[,i]]))
for (i in seq_len(nrow(known))) for (k in seq_len(nrow(known))) {
  a <- known[i,]
  other <- known[k,]
  result <- v1_duration_known(a,other,2,5)
  target <- 2.5*c(range(opportunity[,i]/opportunity[,k]),1,sum(a)/sum(other))
  stopifnot(max(abs(unname(result)-target))<1e-10)
}

# Verify the simpler sufficient conditions for the post-hoc request.
rq <- t$summary_request
stopifnot(identical(rq$later,2023:2025),all(rq$cap_minutes>=60),
          all(rq$sufficient_sets_at_hour==c(234,117,160)),
          all(rq$sufficient_sets_at_cap==c(127,75,97)))
for (k in 1:3) {
  earlier <- x[x$year==2022,]
  later <- x[x$year==rq$later[k],]
  enough <- function(n,h) later$catches*n*min(h,later$hi)>
                          earlier$catches*later$n*later$hi
  u <- rq$sufficient_sets_at_hour[k]
  v <- rq$sufficient_sets_at_cap[k]
  stopifnot(enough(u,1),!enough(u-1,1),enough(v,later$hi),!enough(v-1,later$hi))
}
# Exploratory witnesses after inspecting the 5.5-hour sensitivity.
# The first obeys positive durations and both rounded margins.
short <- c(rep(5.49,118),rep(1/60,302))
uniform <- rep(1.84,300)
example <- v1_duration_known(short,uniform,24,57)
stopifnot(round(mean(short),1)==1.6,round(mean(uniform),1)==1.8,
          abs(example["lower"]-57*sum(pmin(short,1.84))/(24*300*1.84))<1e-10,
          abs(example["lower"]-.955823)<1e-6)
# With a positive minimum, first give every set that minimum and
# concentrate the remaining time. The chord argument is unchanged.
five <- 5/60
extreme <- five+fill(420,420*(1.55-five),5.5-five)
ratio5 <- v1_duration_known(extreme,rep(1.85,300),24,57)
stopifnot(min(extreme)>=five,max(extreme)<=5.5,abs(mean(extreme)-1.55)<1e-10,
          abs(ratio5["lower"]-1.011622)<1e-6)
cat("Post-hoc examples, 2023 / 2022:",example["lower"],ratio5["lower"],"\n")
for (i in seq_len(nrow(t$minimum))) {
  g <- t$minimum[i,]
  h <- g$min_minutes/60
  times <- h+fill(420,420*(1.55-h),g$max_hours-h)
  later <- x[x$year==g$later,]
  minimum <- later$catches*sum(pmin(times,later$hi))/(24*later$n*later$hi)
  if (h>0) stopifnot(abs(minimum-
    v1_duration_known(times,rep(later$hi,later$n),24,later$catches)["lower"])<1e-10)
  stopifnot(abs(g$lower-minimum)<1e-9)
}
# An exceptional 2025 set against a two-hour cap on every other set.
# Start with the exceptional draw, then concentrate the remaining time.
exception <- function(hours) {
  times <- c(hours,fill(423,424*1.55-hours,2))
  105*315*1.55/(101*sum(pmin(times,1.55)))-1
}
single <- uniroot(exception,c(2,6),tol=1e-11)$root
stopifnot(abs(single-4.4634)<.0001,exception(2.01)<0)
cat("2025 / 2024 parity, a single exception in hours:",single,"\n")
if (export) dir.create(.v1_duration_root,showWarnings=FALSE,recursive=TRUE)
for (nm in names(t)) {
  path <- file.path(.v1_duration_root,paste0(nm,".csv"))
  if (export && !file.exists(path)) write.csv(t[[nm]],path,row.names=FALSE)
  q <- read.csv(path)
  stopifnot(identical(names(q),names(t[[nm]])),identical(dim(q),dim(t[[nm]])),
            isTRUE(all.equal(q,t[[nm]],check.attributes=FALSE,tolerance=1e-10)))
}
cat("Effort tables, 180 bounds pairs and 15 duration thresholds verified.\n")
cat(nrow(slopes),"concave curves,",nrow(alloc),"allocations,",
    nrow(known)^2,"fixed-duration pairs. Maximum grid discrepancy",err,"\n")
print(subset(z,earlier==2022),row.names=FALSE,digits=5)
