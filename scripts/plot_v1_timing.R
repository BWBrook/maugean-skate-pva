#!/usr/bin/env Rscript
# Illustration of a measured-history control and the endpoint lag.
root <- "docs/evidence/v1-oxygen/sensitivity/timing"
tab <- function(n) read.csv(file.path(root,paste0(n,".csv")))
a <- subset(tab("blends"),weight==.65 & midpoint==25 & panel %in% c("original","fixed"))
j <- subset(tab("comparison"),hyp=="HJ")
ex <- function(file,h,amount,cell) {
  v <- tab(file)
  d <- subset(v,hyp==h & clock=="measured" & panel=="original" &
              season=="warm" & replacement==0 & weight==amount)
  chosen <- d[d$cell==cell & (if (h=="HJ") d$juv_half==25 else d$egg_half==32.5),]
  stopifnot(nrow(chosen)==1)
  x <- as.numeric(chosen[paste0("f",2014:2023)])
  y <- as.numeric(chosen[paste0("r",2014:2023)])
  z <- 50*(x+y)/chosen$response
  stopifnot(abs(sum(z)-100)<1e-7)
  z
}
juv <- ex("years-hj","HJ",.65,"TH_warm")
egg <- ex("years-original","HE",.50,"TH_deep_warm")
ink <- "#132F3C"
sub <- "#425F69"
rule <- "#D7E1E4"
cool <- "#006E74"
warm <- "#AF4729"
navy <- "#365781"
sand <- "#FAEDCB"
label <- function(x,y,s,cex=.82,col=ink,font=1,adj=0)
  text(x,y,s,cex=cex,col=col,font=font,adj=c(adj,.5))
line <- function(x,y,x1=x,y1=y,col=rule,lwd=1.2,...)
  segments(x,y,x1,y1,col=col,lwd=lwd,...)
dir.create("docs/figures",showWarnings=FALSE,recursive=TRUE)
png("docs/figures/v1-timing.png",width=1800,height=1350,res=150,type="cairo",bg="white")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend=1)
plot.new()
plot.window(c(0,100),c(0,75))
label(3,71.8,"The oxygen signal depends on timing and life stage",1.47,font=2)
label(3,68.6,"Each test changes oxygen by ±2 saturation points in one season during 2014–23 and counts mature skates on 1 January 2024.",.86,sub)
line(3,66.1,97)
label(3,63.7,"A   Juvenile exposure in the WHA",1.04,font=2)
label(3,61.2,"65% mid-layer weight. Dots give 60-month medians.",.80,sub)
x <- function(x) 11.6+(x-10)*.51
rect(x(10),44.2,x(52),57.4,col="#EEF3F8",border=NA)
line(x(25),44.2,x(25),57.4,col=navy,lty=2,lwd=1.8)
for (s in c("warm","cool")) {
  k <- if (s=="warm") warm else cool
  off <- if (s=="warm") .93 else -.93
  rr <- subset(a,season==s & zone=="WHA")
  yy <- ifelse(rr$panel=="original",53.6,47.5)+off
  line(x(rr$p10),yy,x(rr$p90),col=k,lwd=2.2)
  points(x(rr$median),yy,pch=16,cex=.98,col=k)
}
label(10.3,53.6,"Original",.80,ink,2,1)
label(10.3,47.5,"Six sites",.80,ink,2,1)
label(x(25),58.5,"25% reference",.75,navy,2,.50)
label(31.0,58.5,"Warm",.80,warm,2)
label(38.5,58.5,"Cool",.80,cool,2)
line(x(10),44.2,x(80))
label(x(seq(10,80,10)),42.85,seq(10,80,10),.76,sub,adj=.5)
label(x(45),40.7,"Blended saturation (%)",.83,sub,adj=.5)
label(3,38.1,"Bars span the 10th–90th percentiles. Shading marks",.77,sub)
label(3,36.1,"the 10–52% range of assumed response midpoints.",.77,sub)
line(50,35.4,50,64.2)
label(53,63.7,"B   Warm minus cool juvenile response",1.04,font=2)
label(53,61.2,"Largest zone response in each season, 270 comparisons.",.80,sub)
xx <- function(x) 79.5+36*x
line(xx(0),44.2,xx(0),58.25,col="#78949E",lwd=1.7)
for (i in 1:3) {
  name <- c("measured","flat","exchanged")[i]
  y <- 56.4-(i-1)*4.85
  q <- j$gap[j$clock==name]
  k <- c(warm,navy,cool)[i]
  label(53,y,c("Recorded","Year mean","Swapped")[i],.82,ink,2)
  line(xx(min(q)),y,xx(max(q)),col=k,lwd=2.6)
  points(xx(median(q)),y,pch=16,cex=1.03,col=k)
  label(xx(median(q)),y+1.55,sprintf("%+.3f",median(q)),.76,k,2,.5)
}
line(xx(-.42),44.2,xx(.46))
ticks <- c(-.4,-.2,0,.2,.4)
label(xx(ticks),42.85,ticks,.76,sub,adj=.5)
label(xx(.02),40.7,"Difference in annual log points",.83,sub,adj=.5)
label(53,38.1,"Bars span the grid. Dots mark medians. The two controls",.77,sub)
label(53,36.1,"flatten each year or exchange its two six-month blocks.",.77,sub)
line(3,34.1,97)
label(3,31.75,"C   Share of the ten-year response attributable to each exposure year",1.05,font=2)
label(3,29.3,"Table Head, November–April, original profiles and higher productivity. The two examples use the same date for the final census.",.82,sub)
x <- function(i) 12.7+(i-1)*8.9
y <- function(n) 9.8+n*.55
rect(x(8)-4.3,y(0),x(10)+4.3,y(30),col=sand,border=NA)
for (n in seq(0,30,10)) {
  line(x(1)-4.3,y(n),x(10)+4.3)
  label(7.2,y(n),paste0(n,"%"),.74,sub,adj=1)
}
for (i in 1:10) {
  rect(x(i)-2.8,y(0),x(i)-.18,y(juv[i]),col=navy,border=NA)
  if (egg[i]>0) rect(x(i)+.18,y(0),x(i)+2.8,y(egg[i]),col=cool,border=NA)
}
label(x(9),24.7,"New hatches cannot mature",.77,ink,2,.5)
label(x(9),22.8,"by the census",.77,ink,2,.5)
label(x(1:10),8.35,2014:2023,.77,sub,adj=.5)
rect(5,4.4,7,6.2,col=navy,border=NA)
label(8,5.3,"Juvenile survival, both layers, 25% midpoint",.81,navy,2)
rect(52.5,4.4,54.5,6.2,col=cool,border=NA)
label(55.5,5.3,"Egg survival, deep layer, 32.5% midpoint",.81,cool,2)
label(5,2.2,"Each colour sums to 100%. Contributions average the two orders of switching years from the negative to the positive shift.",.79,sub)
invisible(dev.off())
