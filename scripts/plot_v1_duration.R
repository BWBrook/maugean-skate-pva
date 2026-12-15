#!/usr/bin/env Rscript
# Lower catch-rate ratios across the common response class.
source("R/v1_duration.R")
tab <- function(name) read.csv(file.path(.v1_duration_root,paste0(name,".csv")))
x <- tab("margins")
a <- x[x$year==2022,]
b <- x[x$year>2022,]
r <- subset(tab("contrasts"),earlier==2022)
q <- tab("summary_request")
stopifnot(identical(b$year,r$later),identical(b$year,q$later))
ink <- "#132F3C"
muted <- "#405F6D"
rule <- "#D6E3E6"
color <- c("#AE4429","#284F84","#006F6D")
label <- function(x,y,s,cex=.86,col=ink,font=1,adj=0)
  text(x,y,s,cex=cex,col=col,font=font,adj=c(adj,.5))
line <- function(x,y,x1=x,y1=y,col=rule,lwd=1.3,...)
  segments(x,y,x1,y1,col=col,lwd=lwd,...)
dir.create("docs/figures",showWarnings=FALSE,recursive=TRUE)
png("docs/figures/v1-duration.png",width=1800,height=1296,res=150,type="cairo",bg="white")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend=1)
plot.new()
plot.window(c(0,100),c(0,72))
label(3,68.8,"How much of the rise could net duration explain?",1.49,font=2)
label(3,65.5,"Each curve gives the smallest possible ratio of catch per unit of effective effort in a later survey to that in 2022.",.94,muted)
line(3,63.0,97)
label(3,60.5,"A   Lower bound on the catch-rate ratio",1.07,font=2)
label(3,57.9,"Unknown individual soak times, allowing for rounding of all reported means.",.81,muted)
px <- function(h) 8+(h-1.55)*6.62
py <- function(v) 27+4.25*v
rect(px(a$lo),py(0),px(10),py(1),col="#F8EBD7",border=NA)
for (i in 0:6) {
  line(px(a$lo),py(i),px(10),col=if (i==1) ink else rule)
  label(6.6,py(i),if (i==1) "1×" else paste0(i,"×"),.8,
        if (i==1) ink else muted,if (i==1) 2 else 1,1)
}
for (h in c(2,5.5)) line(px(h),py(0),px(h),py(6),col="#829BA7",lwd=1.5,lty=2)
label(px(c(2,5.5)),py(6)+1.25,c("2 h limit","5.5 h limit"),.8,muted,2,.5)
u <- sort(unique(c(seq(1.55,10,by=.005),r$threshold)))
for (k in 1:3) {
  f <- function(h) r$per_set[k]*v1_duration_floor(a$n,a$lo,h,b$hi[k],"concave")
  value <- vapply(u,f,numeric(1))
  stopifnot(abs(f(r$threshold[k])-1)<1e-10,diff(range(value))>1,
            max(diff(value))<1e-9)
  lines(px(u),py(value),col=color[k],lwd=3.3)
  points(px(r$threshold[k]),py(1),pch=21,cex=1.3,bg=color[k],col="white",lwd=1.45)
  label(px(r$threshold[k]),py(1)-3.18,sprintf("%.2f h",r$threshold[k]),.8,color[k],2,.5)
}
label(px(2.22),py(1)-2.0,"Reversal possible",.78,"#775326",2)
label(px(2:10),25.62,2:10,.8,muted,adj=.5)
label(px(5.8),23.3,"Maximum duration allowed in 2022 (hours)",.9,muted,adj=.5)
line(67.4,22.0,67.4,61.0)
label(70,60.5,"B   A check with one count",1.01,font=2)
label(70,56.95,"How many of the 420 sets in 2022",.82,muted)
label(70,54.7,"lasted at least one hour?",.82,muted)
for (i in 1:3) {
  y <- 49-(i-1)*6
  label(70,y,b$year[i],.92,color[i],2)
  rect(76,y-1.07,96.6,y+1.07,col="#EDF2F4",border=NA)
  end <- 76+20.6*q$sufficient_sets_at_hour[i]/a$n
  rect(76,y-1.07,end,y+1.07,col=color[i],border=NA)
  label(end+.7,y,q$sufficient_sets_at_hour[i],.85,color[i],2)
}
label(70,32.5,"These counts suffice for the later rate",.80,muted)
label(70,30.25,"to exceed the 2022 rate for every",.80,muted)
label(70,28,"response curve considered here.",.80,muted)
label(70,24.55,"Actual counts are unknown.",.81,ink,2)
line(3,20.8,97)
label(3,18.15,"Reading the curves",1.02,font=2)
for (i in 1:3) {
  x0 <- 59+13*(i-1)
  line(x0,18.15,x0+3.1,col=color[i],lwd=3.3)
  label(x0+3.8,18.15,b$year[i],.88,color[i],2)
}
label(3,15.05,"At a two-hour maximum the lower bounds for 2023, 2024 and 2025 are about 2.58, 4.35 and 3.36 times the 2022 rate.",.91)
label(3,12.45,"Dots mark where each lower bound first reaches one. Each pair is assessed separately.",.88)
label(3,8.45,"Each comparison assumes a common nondecreasing, concave response to duration. We hold catches fixed and allow the",.85,muted)
label(3,6.15,"individual times to vary subject to the annual means. The limits are conditional assumptions. Site, season, gear and",.85,muted)
label(3,3.85,"sampling variability could still change the interpretation of the catch rates.",.85,muted)
invisible(dev.off())
