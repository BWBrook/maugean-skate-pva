#!/usr/bin/env Rscript
# Purely artificial distributions. This check uses no survey or CKMR outcome.
source("scripts/v1_setup.R")
source("R/v1_external.R")
ctx <- v1_context()
set.seed(51280L)
x <- c(-1.5,-.5,3,3,10)
w <- c(1,3,1,5,0)
p <- w/sum(w)
y <- .91
manual <- sum(p*abs(x-y))-.5*sum(outer(p,p)*abs(outer(x,x,"-")))
stopifnot(abs(v1_crps(x,w,y)-manual)<1e-12, v1_crps(3,1,3)==0)
s <- .27
cdf <- function(z) vapply(z,function(a) sum(p*pnorm(a,x,s)),numeric(1))
area <- integrate(function(u) cdf(u)^2,-Inf,y,rel.tol=1e-10)$value+
        integrate(function(u) (1-cdf(u))^2,y,Inf,rel.tol=1e-10)$value
stopifnot(abs(v1_crps(x,w,y,s)-area)<1e-9)
a <- data.frame(hyp="H0",mapping="all",prior=c(.2,.8),posterior=c(.6,.4),survey=c(.5,.5),
                adult_arithmetic=c(1,1),lambda_endpoint=c(.95,1.15),survival=c(.5,.5))
score <- function(target,estimate,...) v1_external_score(ctx,a,"H0","all","posterior",target,estimate,...)
base <- ctx$bundle$params$n0_2014_free_swimming
n <- score("adult_arithmetic",base)
l <- score("lambda_endpoint",1)
e <- score("survival",.5)
se <- .23
lim <- plogis(qnorm(c(.025,.975))*se)
u <- score("survival",.5,lim[1],lim[2],.95)
stopifnot(n$covered90,abs(n$log_density-dnorm(0,0,v1_chao_sd(ctx),log=TRUE))<1e-10,
          abs(l$pr_decline-.6)<1e-12,is.na(l$log_density),
          is.na(e$log_density),e$crps==0,u$crps==0,
          abs(u$measurement_sd-se)<1e-10,abs(u$log_density-log(4*dnorm(0,0,se)))<1e-10,
          inherits(try(score("survival",.5,.2,.4,.95),silent=TRUE),"try-error"))
cat("Artificial continuous and discrete CRPS, interval, density and transformation checks passed\n")
