#!/usr/bin/env Rscript
# Summarise the post-lock experiments. Original two-point results must
# reproduce the frozen analysis before any sensitivity is reported.
source("scripts/v1_setup.R")
source("scripts/check_v1.R")
args <- commandArgs(trailingOnly=TRUE)
quick <- "--quick" %in% args
first <- "--graded-only" %in% args || quick
refine <- "--refine" %in% args
stopifnot(!quick || !refine)
x <- v1_context()
stamp <- v1_code_stamp(v1_fold(v1_input(x,TRUE),"train"))
full <- v1_data_hash(v1_input(x,TRUE))
v1_lock_check()
load_run <- function(name) {
  path <- file.path("outputs",paste0("v1_review_",name,if (quick) "_quick" else ""),"result.rds")
  a <- readRDS(path)
  stopifnot(identical(a$stamp,stamp),identical(a$full_hash,full),
            all(abs(tapply(a$pop$prob,list(a$pop$index,a$pop$extended),sum)-1)<1e-9),
            all(abs(tapply(a$jobs$prior,a$jobs$u,sum)-1)<1e-10))
  a
}
root <- if (first) "outputs/v1_review_preview" else "docs/evidence/v1-diagnostics"
dir.create(root,showWarnings=FALSE)
save_table <- function(x,file) {
  stopifnot(!anyNA(x))
  write.csv(x,file.path(root,paste0(file,".csv")),row.names=FALSE)
}
bind <- function(keys,fn) do.call(rbind,lapply(keys,fn))
integrate_ll <- function(d,prior) v1_weighted_logmean(d,prior)
summarise <- function(run,levels,linear=FALSE) {
  bind(c(FALSE,TRUE),function(more) {
    tab <- subset(run$tab,u %in% levels & extended==more)
    pop <- subset(run$pop,u %in% levels & extended==more)
    tab$p <- tab$prior*(if (linear) tab$H else 1)
    tab$p <- tab$p/sum(tab$p)
    tab$train <- v1_softmax(log(tab$p)+tab$log_train)
    tab$post <- v1_softmax(log(tab$p)+tab$log_full)
    j <- match(pop$index,tab$index)
    stopifnot(!anyDuplicated(tab$index),all(pop$hyp==tab$hyp[j]),all(pop$u==tab$u[j]))
    pop$wt <- pop$prob*tab$post[j]
    stopifnot(abs(sum(pop$wt)-1)<1e-9)
    bind(c(sort(unique(tab$hyp)),"mixture"),function(h) {
      t <- tab[tab$hyp==h | h=="mixture",]
      g <- pop[pop$hyp==h | h=="mixture",]
      value <- function(key) integrate_ll(t[[key]],t$p)
      train <- value("log_train")
      count <- value("log_count")
      joint <- value("log_full")
      w <- g$wt/sum(g$wt)
      qs <- v1_quantile(g$lambda,w,c(.05,.5,.95))
      data.frame(hyp=h,levels=length(levels),weight=if (linear) "proportional_H" else "equal",
                 dispersion=if (more) "extended" else "original",
                 prior=sum(t$p),train=sum(t$train),post=sum(t$post),
                 log_train=train,log_full=joint,score_count=count-train,
                 score_joint=joint-train,
                 p_k1=weighted.mean(t$pk,t$post),p_phi10=weighted.mean(t$pj,t$post),
                 mean_hatch=sum(w*g$H),p05=qs[1],p50=qs[2],p95=qs[3],
                 p_decline=sum(w[g$lambda<1]),p_below_095=sum(w[g$lambda<.95]),
                 survival=v1_quantile(g$survival,w,.5))
    })
  })
}
r <- load_run("graded")
all_levels <- sort(unique(r$tab$u))
stopifnot(identical(all_levels,if (quick) c(0,.5,1) else (0:16)/16))
compare <- list(summarise(r,c(0,1)),summarise(r,all_levels),summarise(r,all_levels,TRUE))
if (!quick) compare[[4]] <- summarise(r,(0:8)/8)
if (refine) {
  more <- load_run("refine")
  for (key in c("tab","pop")) {
    more[[key]]$index <- more[[key]]$index+nrow(r$jobs)
    r[[key]] <- rbind(r[[key]],more[[key]])
  }
  compare[[5]] <- summarise(r,(0:32)/32)
}
graded <- do.call(rbind,compare)
base <- subset(graded,levels==2 & dispersion=="original")
read_public <- function(s) read.csv(file.path("docs/evidence/v1-hindcast",paste0(s,".csv")))
scores <- subset(read_public("scores"),input=="survey_and_tags")
branches <- read_public("branch-scores")
post <- subset(branches,branch=="primary")
if (!quick) {
  k <- match(base$hyp,scores$model)
  j <- match(base$hyp,post$hyp)
  stopifnot(max(abs(base$log_train-post$log_ev_train[j]),abs(base$log_full-post$log_ev_full[j]),
                abs(base$score_count-scores$counts[k]),abs(base$score_joint-scores$joint[k]),
                abs(base$post-post$post_full[j])) < 1e-8)
  frozen <- read.csv("docs/evidence/ckmr-freeze/predictions.csv")
  lambda <- subset(frozen,mapping=="all" & target=="lambda_endpoint" & conditioning=="posterior")
  i <- match(base$hyp,lambda$hyp)
  stopifnot(max(abs(base$p_decline-lambda$pr_decline[i]),abs(base$p50-lambda$p50[i]))<1e-8)
  pooled <- subset(graded,hyp=="mixture" & dispersion=="original" & weight=="equal")
  delta <- abs(pooled$p_decline[pooled$levels==17]-pooled$p_decline[pooled$levels==9])
  cat("Absolute change in decline probability for nine to 17 levels",delta,"\n")
  if (delta>.03 && !refine && !first) stop("Run --refine before assembling the results")
}
# Log Bayes factor for replacement compared with operational productivity.
# The order of contributions (counts, marks, tags) is explicit.
bf <- bind(c(-1,0,.5,1),function(soak) {
  bind(c("train","full"),function(k) {
    t <- subset(r$block,stage==k & delta==soak)
    L <- function(u) {
      g <- t[t$u==u,]
      stopifnot(abs(sum(g$prior)-1)<1e-10)
      vapply(g[c("counts","survey","joint")],integrate_ll,numeric(1),prior=g$prior)
    }
    f <- unname(L(0)-L(1))
    data.frame(stage=k,soak=if (soak<0) "integrated" else as.character(soak),
               counts=f[1],size_increment=f[2]-f[1],tag_increment=f[3]-f[2],
               joint=f[3],odds=exp(f[3]))
  })
})
if (!quick) {
  evidence <- subset(branches,hyp=="mixture" & branch %in% c("replacement_0","replacement_1"))
  i <- match(c("replacement_1","replacement_0"),evidence$branch)
  reference <- c(-diff(evidence$log_ev_train[i]),-diff(evidence$log_ev_full[i]))
  stopifnot(max(abs(reference-bf$joint[bf$soak=="integrated"]))<1e-9)
}
profile <- bind(c(FALSE,TRUE),function(more) {
  a <- subset(r$tab,extended==more)
  z <- bind(sort(unique(a$u)),function(v) {
    t <- subset(a,u==v)
    data.frame(extended=more,u=v,hatch=t$H[1],
               log_train=integrate_ll(t$log_train,t$prior),log_full=integrate_ll(t$log_full,t$prior))
  })
  z$train <- v1_softmax(z$log_train)
  z$post <- v1_softmax(z$log_full)
  z
})
if (!first) {
  e <- load_run("event")
  event <- summarise(e,c(0,1))
  # HA is exactly the original HA model under either observation law.
  one <- subset(event,hyp=="HA")
  ref <- subset(graded,hyp=="HA" & levels==2)
  for (key in c("log_full","log_train","p_decline","score_count","survival","p_k1","p_phi10")) {
    stopifnot(max(abs(one[[key]]-ref[[key]]))<1e-8)
  }
  stopifnot(all(abs(event$prior[event$hyp!="mixture"]-.2)<1e-10))
  save_table(event,"common-event")
  print(event[,c("hyp","dispersion","post","score_joint","p_decline")],digits=4,row.names=FALSE)
}
save_table(graded,"graded")
save_table(bf,"background-evidence")
save_table(profile,"productivity-profile")
print(subset(graded,hyp=="mixture",select=c(levels,weight,dispersion,score_joint,p_decline,p_below_095,
                                        p05,p50,p95,p_k1,p_phi10)),digits=4,row.names=FALSE)
print(bf,digits=4,row.names=FALSE)
