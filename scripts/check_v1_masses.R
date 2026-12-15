#!/usr/bin/env Rscript
# Optional bulk audit after the Stage B run. Re-index the structural grid,
# independently sum ordinary probabilities, and evaluate individual dates,
# NB and beta-binomial masses directly for three rows in each component.
# The compact public checks are in check_v1_archive.R.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
v1_lock_check()
x <- v1_context()
root <- "outputs/v1_hindcast"
train <- readRDS(file.path(root,"forecast.rds"))$run
whole <- readRDS(file.path(root,"score.rds"))$run
obs <- v1_read_surveys()
tel <- read.csv("data/telemetry-2019-individuals.csv")
days <- seq(as.Date("2018-11-01"),as.Date("2019-10-31"),by="day")
alive <- outer(days,as.Date(tel$release_date),">") & outer(days,as.Date(tel$end_date),"<=")
dead <- outer(days,as.Date(tel$end_date[tel$fate=="dead"])+1,"==")
stopifnot(sum(alive)==4620L,sum(dead)==11L)
d <- whole$design
states <- read.csv(file.path(root,"freeze/state-probabilities.csv"))
a <- subset(states,mapping=="all")
keys <- c("egg_half","juv_half","excess","move","pulse","replacement")
settings <- v1_settings(x)
rates <- expand.grid(r=settings$rate,delta=c(0,.5,1),size=c(2,6,20))
check_row <- function(ctx,z,window) {
  p <- v1_predict(ctx,z,v1_analysis_config(ctx),window)
  dep <- ctx$survey_eff$cpue_deployments
  soak <- ctx$survey_eff$mean_soak_hours
  y <- obs$count
  m <- obs$measured
  j <- obs$juvenile
  cprob <- sapply(1:6,function(i) {
    mu <- rates$r*dep[i]*soak[1]*(soak[i]/soak[1])^rates$delta*
      p$vulnerable[i]/p$vulnerable[1]
    dnbinom(y[i],size=rates$size,mu=mu)
  })
  bprob <- sapply(c(20,80,Inf),function(phi) {
    if (is.infinite(phi)) return(dbinom(j,m,p$juvenile))
    alpha <- p$juvenile*phi
    beta0 <- (1-p$juvenile)*phi
    choose(m,j)*beta(j+alpha,m-j+beta0)/beta(alpha,beta0)
  })
  month <- as.integer(format(days,"%m"))
  season <- format(days,"%Y")=="2019" & month<=window
  expo <- if (window==12) rep(1/365,365) else season/(window*as.vector(table(month))[month])
  daily <- ctx$bundle$params$v1_tag_annual_survival^(1/365)*(1-z$excess)^expo
  tag <- sum(log(daily)*rowSums(alive)+log(1-daily)*rowSums(dead))
  c(tag=tag,tc=log(mean(apply(cprob[,1:3],1,prod))),fc=log(mean(apply(cprob,1,prod))),
    ts=log(mean(apply(bprob[1:3,],2,prod))),fs=log(mean(apply(bprob,2,prod))))
}
prob <- list()
err <- numeric()
tested <- 0L
for (i in seq_len(nrow(d))) {
  des <- d[i,]
  ctx <- v1_timing(x,des$calendar)
  grid <- v1_grid(ctx,des$hyp,pulse=FALSE,slopes=v1_slopes(ctx),backgrounds=TRUE)
  stopifnot(nrow(grid)==des$structural_nodes)
  rows <- a[a$component==i,]
  id <- function(z) do.call(paste,z[keys])
  j <- match(id(grid),id(rows))
  stopifnot(!anyNA(j),!anyDuplicated(id(rows)),length(unique(j))==nrow(rows))
  tr <- train$pieces[[i]]$training_mass
  f <- whole$pieces[[i]]$full_mass
  q <- data.frame(tag=f$tag,tc=tr$counts,fc=f$counts,ts=tr$size,fs=f$size)
  pick <- c(1L,which.max(q$tag+q$fc+q$fs),nrow(q))
  if (anyDuplicated(pick)) pick[2] <- ceiling(nrow(q)/2)
  for (b in pick) {
    direct <- check_row(ctx,grid[b,],des$window)
    err <- c(err,max(abs(direct-as.numeric(q[b,]))))
  }
  tested <- tested+nrow(q)
  z <- with(q,cbind(prior=rep(1,nrow(q)),train=exp(tc+ts+tag),
                    count=exp(fc+ts+tag),posterior=exp(fc+fs+tag),
                    survey_train=exp(tc+ts),survey_count=exp(fc+ts),survey=exp(fc+fs)))
  sum_states <- rowsum(z*des$prior/nrow(q),j)
  stopifnot(all(as.integer(rownames(sum_states))==rows$state))
  prob[[i]] <- data.frame(hyp=des$hyp,component=i,state=rows$state,sum_states)
}
z <- do.call(rbind,prob)
stopifnot(all(z$component==a$component),all(z$state==a$state),
          length(err)==99L,max(err)<1e-8,tested==616410L)
for (col in c("prior","posterior","survey"))
  stopifnot(max(abs(z[[col]]/sum(z[[col]])-a[[col]]))<1e-10)
scores <- read.csv(file.path(root,"score/scores.csv"))
for (i in which(scores$input!="counts")) {
  row <- scores[i,]
  w <- if (row$model=="mixture") z else z[z$hyp==row$model,]
  v <- if (row$input=="survey") c("survey_train","survey_count","survey") else
    c("train","count","posterior")
  u <- colSums(w[v])
  stopifnot(abs(log(u[2]/u[1])-row$counts)<1e-9,abs(log(u[3]/u[2])-row$size_given_counts)<1e-9,
            abs(log(u[3]/u[1])-row$joint)<1e-9)
}
cat(sprintf("Verified %d rows, %d paired states and all 16 biological score decompositions\n",
            tested,nrow(z)))
cat(sprintf("Largest log-mass discrepancy across %d direct row checks %.3g\n",length(err),max(err)))
