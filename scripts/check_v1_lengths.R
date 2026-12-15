#!/usr/bin/env Rscript
# Post-fit diagnostic, never a likelihood. Average within-sex length CDFs
# over every original structural row. Keep all six-survey weights fixed
# when varying length scatter. The sex totals do not update the weights.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly=TRUE)
workers <- v1_workers(args)
quick <- "--quick" %in% args
ctx <- v1_context()
s <- readRDS("outputs/v1_hindcast/score.rds")
stopifnot(identical(s$stamp,v1_code_stamp(v1_input(ctx))),
          identical(s$full_hash,v1_data_hash(v1_input(ctx,TRUE))))
fit <- s$run
design <- fit$design
cv <- c(0,ctx$bundle$params$v1_length_cv,v1_limits(ctx,"v1_length_cv")[2])
cuts <- seq(400,850,50)
bins <- length(cuts)+1L
settings <- expand.grid(year=.V1_YEARS,cut_mm=cuts,sex=c("F","M"),cv=cv,stringsAsFactors=FALSE)
# Probe what happens inside each of the two fitted classes. Apply ratios
# to each structural row before averaging. The sex and class totals do
# not reweight the candidate rows in this diagnostic.
other <- which(settings$cut_mm!=600)
lookup <- function(z) paste(z$year,z$sex,z$cv)
ref <- which(settings$cut_mm==600)
den <- ref[match(lookup(settings[other,]),lookup(settings[ref,]))]
small <- settings$cut_mm[other]<600
extended <- rbind(data.frame(settings,conditional=FALSE),
                  data.frame(settings[other,],conditional=TRUE))
within_size <- function(y) {
  joint <- y[,other,drop=FALSE]
  limit <- y[,den,drop=FALSE]
  stopifnot(all(limit>0 & limit<1))
  conditional <- joint/limit
  conditional[,!small] <- (joint[,!small]-limit[,!small])/(1-limit[,!small])
  stopifnot(all(conditional>= -1e-10 & conditional<=1+1e-10))
  cbind(y,conditional)
}
pair <- v1_grid(ctx,"H0",slopes=v1_slopes(ctx),pulse=FALSE)[c("l50","slope")]
np <- nrow(pair)
stopifnot(np==135L,!anyDuplicated(pair))
g <- function(tl) plogis(sweep(outer(tl,pair$l50,"-"),2,pair$slope,"*"))
# Integrate retention separately in each length interval. Thresholds for
# the CDF, size-dependent availability and bin edges align exactly. Check
# the numerical grid at twice the resolution. The upper tail is bounded.
kernel <- function(v,step) {
  if (v==0) {
    bin <- findInterval(ctx$tl,cuts)+1L
    return(do.call(cbind,lapply(seq_len(bins),function(b) g(ctx$tl)*(bin==b))))
  }
  sd <- sqrt(log1p(v^2))
  mu <- log(ctx$tl)-sd^2/2
  upper <- 2000
  stopifnot(max(plnorm(upper,mu,sd,lower.tail=FALSE))<1e-14)
  edges <- c(0,cuts,upper)
  do.call(cbind,lapply(seq_len(bins),function(b) {
    breaks <- seq(edges[b],edges[b+1],by=step)
    prob <- pnorm(outer(mu,breaks,function(m,z) log(z)-m),0,sd)
    bin_mass <- prob[,-1,drop=FALSE]-prob[,-ncol(prob),drop=FALSE]
    bin_mass %*% g(breaks[-1]-step/2)
  }))
}
K <- lapply(cv,kernel,step=.25)
coarse <- lapply(cv,kernel,step=.5)
error <- max(abs(unlist(K)-unlist(coarse)))
stopifnot(error<5e-5)
rm(coarse)
# Direct quadrature over standard normal deviates across each threshold.
# This also verifies the annual mean to lognormal location conversion.
direct_error <- numeric()
for (k in 2:3) for (i in c(1,37,67,110,204,250,305)) for (r in c(1,63,135)) {
  sd <- sqrt(log1p(cv[k]^2))
  location <- log(ctx$tl[i])-sd^2/2
  edges <- pmin(9,pmax(-9,(log(c(0,cuts,Inf))-location)/sd))
  fun <- function(z) dnorm(z)*plogis(pair$slope[r]*(exp(location+sd*z)-pair$l50[r]))
  direct <- vapply(seq_len(bins),function(b)
    integrate(fun,edges[b],edges[b+1],abs.tol=1e-11)$value,numeric(1))
  direct_error <- c(direct_error,max(abs(direct-K[[k]][i,seq(r,by=np,length.out=bins)])))
}
stopifnot(max(direct_error)<1e-5)
cat("Largest difference from direct integration",max(direct_error),"\n")
# Size-specific effort effects can be summed by survey before applying
# the two parts of the retention kernel.
split_col <- np*match(600,cuts)
left <- seq_len(split_col)
right <- (split_col+1L):(np*bins)
project <- function(x,proj,z) {
  w <- v1_visit_weights(x,v1_analysis_config(x),z$q_do,z$q_spring,z$q_small)
  by_year <- function(weight) rowsum(weight*proj$visits,x$visit$yi,reorder=FALSE)
  j <- by_year(w$small)
  a <- by_year(w$large)
  ans <- matrix(NA_real_,np,nrow(settings))
  for (sex in c("F","M")) {
    id <- x$sex==sex
    for (k in seq_along(cv)) {
      freq <- cbind(j[,id] %*% K[[k]][id,left],a[,id] %*% K[[k]][id,right])
      # Each np-column block holds one interval for the same ordered
      # retention grid. Sum along intervals, leaving sex and year fixed.
      for (b in 2:bins) {
        at <- (b-1L)*np+seq_len(np)
        freq[,at] <- freq[,at]+freq[,at-np]
      }
      f <- freq[,(bins-1L)*np+seq_len(np)]
      stopifnot(all(f>0))
      y <- vapply(seq_along(cuts),function(b)
        as.vector(t(freq[,(b-1L)*np+seq_len(np)]/f)),numeric(6*np))
      ans[,settings$sex==sex & settings$cv==cv[k]] <- y
    }
  }
  stopifnot(all(is.finite(ans)),all(ans>=0),all(ans<1+1e-10))
  ans
}
one <- function(i) {
  d <- design[i,]
  x <- v1_timing(ctx,d$calendar)
  alt <- v1_replacement(x)
  grid <- v1_grid(x,d$hyp,pulse=FALSE,slopes=v1_slopes(x),backgrounds=TRUE)
  comp <- fit$pieces[[i]]
  mass <- comp$full_mass
  stopifnot(nrow(grid)==length(mass$size))
  w <- v1_softmax(mass$counts+mass$size+mass$tag)
  state <- do.call(paste,grid[c("egg_half","juv_half","excess","move","pulse","replacement")])
  response <- do.call(paste,grid[c("q_do","q_spring","q_small")])
  minimum <- rep(1,nrow(extended))
  maximum <- average <- numeric(nrow(extended))
  modal <- NULL
  for (sub in split(seq_len(nrow(grid)),state)) {
    z <- grid[sub[1],]
    proj <- v1_latent(if (z$replacement) alt else x,z,d$window)
    for (jj in split(sub,response[sub])) {
      stopifnot(all(grid$l50[jj]==pair$l50),all(grid$slope[jj]==pair$slope),length(jj)==np)
      y <- project(x,proj,grid[jj[1],])
      # Crosscheck the original modal point by the original CDF route.
      if (which.max(w) %in% jj) modal <- y[match(which.max(w),jj),]
      y <- within_size(y)
      average <- average+as.vector(crossprod(w[jj],y))
      minimum <- pmin(minimum,apply(y,2,min))
      maximum <- pmax(maximum,apply(y,2,max))
    }
  }
  key <- function(a) paste(a$year,a$sex,a$cut_mm)
  fixed <- which(settings$cv==0)
  match_id <- match(key(comp$length_cdf),key(settings[fixed,]))
  stopifnot(length(modal)==nrow(settings),length(match_id)==120L,
            max(abs(modal[fixed[match_id]]-comp$length_cdf$expected))<1e-10)
  data.frame(component=i,hyp=d$hyp,extended,minimum,maximum,average,
             mass=d$post,within=d$within)
}
ix <- order(-design$structural_nodes)
if (quick) ix <- match(c("H0","HA"),design$hyp)
results <- do.call(rbind,v1_map(ix,one,workers))
if (quick) {
  cat("Two components checked, length integration difference",error,"\n")
} else {
  agg <- function(z,wt,h,settings) {
    row <- z$component
    stopifnot(isTRUE(all.equal(z[seq_len(nrow(settings)),names(settings)],settings,check.attributes=FALSE)))
    value <- tapply(z$average*wt,list(z$year,z$cut_mm,z$sex,z$cv),sum)
    lower <- tapply(z$minimum,list(z$year,z$cut_mm,z$sex,z$cv),min)
    upper <- tapply(z$maximum,list(z$year,z$cut_mm,z$sex,z$cv),max)
    stopifnot(length(value)==nrow(settings),!anyNA(value),
              all(value>=lower-1e-10),all(value<=upper+1e-10),
              abs(sum(wt[!duplicated(row)])-1)<1e-10)
    data.frame(hyp=h,settings,minimum=as.vector(lower),maximum=as.vector(upper),
               average=as.vector(value))
  }
  by <- c(.V1_HYPOTHESES,"mixture")
  collect <- function(conditional) do.call(rbind,lapply(by,function(h) {
    z <- results[(results$hyp==h | h=="mixture") & results$conditional==conditional,]
    agg(z,if (h=="mixture") z$mass else z$within,h,
        if (conditional) settings[other,] else settings)
  }))
  tab <- collect(FALSE)
  shape <- collect(TRUE)
  stopifnot(nrow(tab)==2880L,nrow(shape)==2592L)
  dir.create("outputs/v1_lengths",showWarnings=FALSE)
  write.csv(tab,"outputs/v1_lengths/length-expectations.csv",row.names=FALSE)
  write.csv(shape,"outputs/v1_lengths/within-class.csv",row.names=FALSE)
  cat("Checked modal CDFs for all components over",sum(design$structural_nodes),
      "rows, maximum change in retention mass between resolutions",error,"\n")
}
