#!/usr/bin/env Rscript
# Public-table check. Base R only, no new fitting or simulation.
source("R/v1_oxygen_population.R")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(args) || identical(args,"--export"))
dest <- "docs/evidence/v1-oxygen"
get_tab <- function(file) {
  saved <- file.path(dest,file)
  if (length(args)) {
    source <- file.path("outputs/v1_oxygen",file)
    if (file.exists(saved)) {
      stopifnot(isTRUE(all.equal(read.csv(source),read.csv(saved),tolerance=1e-9)))
    } else stopifnot(file.copy(source,saved))
  }
  read.csv(saved)
}
pop <- get_tab("population.csv")
s <- get_tab("population-summary.csv")
a <- read.csv("docs/evidence/ckmr-freeze/state-probabilities.csv")
k <- subset(a,mapping=="all" & calendar=="central")
stopifnot(nrow(pop)==2160L,nrow(k)==360L,nrow(s)==686L,
          all(pop$free>=pop$mature),all(pop$mature>=pop$females),
          all(pop$free>=pop$wha),all(pop$wha_share<=1),
          isTRUE(all.equal(s,v1_oxygen_population_summary(pop,k),tolerance=1e-9)))
x <- c(-1,0,.5,2)
y <- c(3,-4,-5,6)
same <- v1_oxygen_parts(x,y,x,y)
other <- v1_oxygen_parts(x,y,y,x)
stopifnot(all(same$level==0),all(same$spatial==y-x),
          all(other$level==y-x),all(other$spatial==0))

# Independently reconstruct effects from ratios, including both orders of
# adding the mean oxygen difference and changing within-layer contrasts.
z <- split(pop,pop$field)
ix <- split(seq_len(nrow(k)),paste(k$hyp,k$replacement))
effects <- function(v) {
  y <- lapply(z,"[[",v)
  contrast <- function(a,b) if (v=="wha_share") y[[a]]-y[[b]] else log(y[[a]]/y[[b]])
  first <- contrast("level","original")
  second <- contrast("fixed","level")
  back1 <- contrast("spatial","original")
  back2 <- contrast("fixed","spatial")
  stopifnot(max(abs(first+second-back1-back2))<1e-12)
  tot <- cbind(fixed=contrast("fixed","original"),narrow=contrast("narrow","original"),
    shared=contrast("shared","original"),level=first,spatial=back1)
  if (v!="wha_share") tot <- exp(tot)-1
  100*cbind(tot,level_part=(first+back2)/2,spatial_part=(second+back1)/2)
}
for (v in unique(s$metric)) {
  deltas <- effects(v)
  neutral <- k$hyp %in% c("H0","HQ","HA")
  if (!v %in% c("wha","wha_share")) neutral <- neutral | k$hyp=="HM"
  stopifnot(max(abs(deltas[neutral,]))<1e-9)
  b <- s[s$metric==v,]
  for (g in ix) {
    d <- b[b$hyp==k$hyp[g[1]] & b$replacement==k$replacement[g[1]],]
    q <- deltas[g,d$contrast,drop=FALSE]
    stopifnot(nrow(d)==7L,all(d$n==length(g)),
              max(abs(d$min-apply(q,2,min)),abs(d$max-apply(q,2,max)),
                  abs(d$max_abs-apply(abs(q),2,max)))<1e-9)
  }
}
print(subset(s,contrast=="fixed" & metric=="mature"),digits=4,row.names=FALSE)
cat("Verified 360 paired histories for six fields and all 686 effect ranges.\n")

# Separate post hoc diagnostic. Verify each marginal from the eight
# recorded hybrid fields, without running the projection again.
diag <- get_tab("zone-diagnostic.csv")
stopifnot(nrow(diag)==60L,!anyNA(diag),
          all(table(diag$juv_half,diag$replacement,diag$field)==1L))
for (key in c("fixed","narrow")) {
  x <- diag[diag$field==key,]
  id <- k$hyp=="HJ"
  stopifnot(all(x$state==k$state[id]),all(x$component==k$component[id]),
            all(x$juv_half==k$juv_half[id]),all(x$replacement==k$replacement[id]),
            max(abs(x$n_000-z$original$mature[id]),abs(x$n_111-z[[key]]$mature[id]))<1e-9)
}
pairs <- list(th=c("000","010","001","011"),sb=c("000","100","001","101"),
              wha=c("000","100","010","110"))
for (i in 1:3) {
  nm <- names(pairs)[i]
  off <- on <- pairs[[i]]
  substr(on,i,i) <- "1"
  ch <- as.matrix(diag[paste0("n_",on)])-as.matrix(diag[paste0("n_",off)])
  tot <- as.numeric(ch%*%c(2,1,1,2)/6)
  stopifnot(max(abs(tot-diag[[nm]]),abs(apply(ch,1,min)-diag[[paste0("min_",nm)]]),
                abs(apply(ch,1,max)-diag[[paste0("max_",nm)]]))<1e-9)
}
stopifnot(max(abs(diag$n_111-diag$n_000-diag$change),
              abs(diag$th+diag$sb+diag$wha-diag$change))<1e-9)
cat("Verified all 480 HJ projections in the exploratory zone breakdown.\n")
