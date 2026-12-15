#!/usr/bin/env Rscript
# Publish compact evidence and verify that it reconciles with the raw runs.
# --core is the initial pre-fit packet. The default adds the independent
# integrated forecast calibration after all its batches have completed.
source("scripts/v1_setup.R")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(all(args=="--core"))
root <- "docs/evidence/v1-audit"
dir.create(root,recursive=TRUE,showWarnings=FALSE)
take <- function(dir,file) read.csv(file.path("outputs",dir,paste0(file,".csv")))
save_table <- function(x,name) {
  stopifnot(nrow(x)>0L,!anyDuplicated(names(x)))
  write.csv(x,file.path(root,paste0(name,".csv")),row.names=FALSE)
}
publish <- function(dir,from,to=from) save_table(take(dir,from),to)
matches <- function(a,b) {
  if (!isTRUE(all.equal(a,b,tolerance=1e-9,check.attributes=FALSE)))
    stop("Reconciliation failed: ",paste(all.equal(a,b,check.attributes=FALSE),collapse=" "))
}

# Verify one entry per acceptance check. Exclude wall times, which are
# machine- and load-dependent, from the portable summary.
v <- take("v0","v0-test-results")
stopifnot(nrow(v)==28L,all(v$passed),setequal(v$id,sprintf("T%02d",1:28)))
v$observed[v$id=="T16"] <- sub(", [0-9.]+s vs glob .*",")",v$observed[v$id=="T16"])
save_table(v,"verification")
a <- take("v0","clock-growth")
stopifnot(nrow(a)==512,!anyNA(a))
stat <- t.test(a$annual,a$monthly0)
stopifnot(all(abs(stat$conf.int)<.002))
s <- data.frame(clock=c("annual","monthly0","monthly7","annual_minus_monthly0"),
                n=nrow(a),r=c(colMeans(a[,-1]),mean(a$annual)-mean(a$monthly0)),
                mcse=c(vapply(a[,-1],sd,numeric(1))/sqrt(nrow(a)),stat$stderr))
s$lower <- s$r-qt(.975,c(rep(511,3),stat$parameter))*s$mcse
s$upper <- 2*s$r-s$lower
save_table(s,"clocks")
for (key in c("diagnostic-ranges","background","telemetry","length-bounds"))
  publish("v1_diagnostics",key)

for (dir in c("v1_synthetic","v1_joint")) {
  joint <- dir=="v1_joint"
  n <- if (joint) 5600L else 4800L
  prefix <- if (joint) "joint" else "initial"
  sm <- take(dir,"replicates")
  score <- take(dir,"scores")
  par <- take(dir,"parameters")
  null <- take(dir,"outer")
  stopifnot(nrow(sm)==n,nrow(score)==n*7L,!anyNA(sm),!anyNA(score),!anyNA(par),
            !anyDuplicated(sm[c("method","seed")]),
            nrow(null)==if (joint) 3000L else 2600L,
            !anyDuplicated(null$seed),!any(null$seed %in% sm$seed),all(null$B==249L))
  s <- v1_summarise_recovery(sm)
  matches(s$confusion,take(dir,"confusion"))
  matches(s$predictive,take(dir,"predictive"))
  matches(v1_summarise_params(par),take(dir,"parameter-recovery"))
  cal <- v1_group(null,c("case","hyp"),function(d) data.frame(B=249,v1_prop(d$reject)))
  matches(cal,take(dir,"calibration"))
  keep <- c("confusion","calibration",if (joint) c("parameter-recovery","predictive") else "retention")
  for (nm in keep) publish(dir,nm,paste0(prefix,"-",nm))
}
# Reconstruct all generator fields, including defaults that were made
# explicit when the separate post-review validation study was added.
design <- take("v1_joint","design")
ctx <- v1_context()
cases <- v1_cases(ctx,TRUE)
current <- do.call(rbind,lapply(names(cases),function(nm) {
  a <- cases[[nm]]
  a$z$replacement <- a$z$replacement %||% 0
  data.frame(case=nm,a$z,rate=a$rate,window_end=a$window_end,as.data.frame(a$cfg))
}))
matches(current[names(design)],design)
save_table(current,"joint-design")
# Number of strong attributions and frequency of the largest weight differ.
# Report support for the two dedicated early-life hypotheses together.
w <- aggregate(cbind(pr_train,pr_full) ~ case+rep,subset(score,hyp %in% c("HE","HJ")),sum)
w <- merge(w,sm[c("case","rep","train","full")],by=c("case","rep"))
ear <- v1_group(w,"case",function(d) {
  do.call(rbind,lapply(c("train","full"),function(k) {
    p <- d[[paste0("pr_",k)]]
    data.frame(fold=k,top=mean(d[[k]] %in% c("HE","HJ")),avg=mean(p),
               strong=sum(p>.8),n=length(p))
  }))
})
stopifnot(subset(ear,case=="steep_repeat" & fold=="full")$top<=subset(ear,case=="H0" & fold=="full")$top)
save_table(ear,"early-attribution")
publish("v1_ablation","ablation")
r <- take("v1_resolution","resolution")
stopifnot(nrow(r)==120)
res <- v1_group(r,"grid",function(x) {
  data.frame(n=nrow(x),max_log_error=max(x$max_log_error),max_prob_change=max(x$max_prob_change),
             changed=sum(x$top!=x$alt))
})
save_table(res,"resolution")
tags <- take("v1_tags","tag-replicates")
stopifnot(nrow(tags)==3600L,!anyDuplicated(tags[c("method","seed")]),all(table(tags$seed)==2))
publish("v1_tags","tag-confusion")
publish("v1_tags","tag-scores")

read_parts <- function(dir,stem) do.call(rbind,lapply(1:10,function(i) take(dir,sprintf("%s%02d",stem,i))))
a <- read_parts("v1_power","part")
stopifnot(nrow(a)==8400L,!anyDuplicated(a[c("seed","hyp")]),all(a$B==249L))
fail <- v1_group(a,c("case","rep"),function(d) data.frame(hyp="all",reject=all(d$reject)))
m <- v1_group(rbind(a[c("case","rep","hyp","reject")],fail),c("case","hyp"),function(d) v1_prop(d$reject))
matches(m,take("v1_power","power"))
stopifnot(all(m$estimate[m$case=="positive_control"]==1),
          identical(m$estimate[m$hyp=="H0"],m$estimate[m$hyp=="HM"]))
save_table(m,"power")
if (!"--core" %in% args) {
  x <- read_parts("v1_calibration","batch")
  c <- take("v1_calibration","calibration")
  stopifnot(nrow(x)==600L,!anyDuplicated(x$seed),nrow(c)==60L,
            all(c$n==ifelse(c$case=="prior",200,100)))
  for (key in c("count","small","wha")) {
    b <- subset(c,metric==key)
    u <- tapply(x[[key]],x$case,mean)
    stopifnot(max(abs(b$estimate-u[b$case]))<1e-10)
  }
  save_table(c,"integrated-calibration")
  controls <- take("v1_controls","calibration")
  stopifnot(nrow(controls)==24L,all(controls$n==100L),setequal(controls$case,c("H0","HA")))
  save_table(controls,"control-calibration")
}
cat("Audit tables reconcile with independent replicates, scores and calibration batches\n")
