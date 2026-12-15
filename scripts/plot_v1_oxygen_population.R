#!/usr/bin/env Rscript
# Effect of changing the station set, relative to the original profiles.
d <- read.csv("docs/evidence/v1-oxygen/zone-diagnostic.csv")
ink <- "#132F3C"
sub <- "#425F69"
rule <- "#D7E1E4"
teal <- "#006A73"
red <- "#AB4229"
navy <- "#35557E"
yellow <- "#F7E6C1"
line <- function(x,y,x1=x,y1=y,col=rule,lwd=1.2,...) segments(x,y,x1,y1,col=col,lwd=lwd,...)
label <- function(x,y,s,cex=.86,col=ink,font=1,adj=0) text(x,y,s,cex=cex,col=col,font=font,adj=c(adj,.5))
dir.create("docs/figures",recursive=TRUE,showWarnings=FALSE)
png("docs/figures/v1-oxygen-population.png",width=1800,height=1332,res=150,type="cairo",bg="white")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend=1)
plot.new()
plot.window(c(0,100),c(0,74))
label(3,70.7,"The largest percentage gain is 1.5 adults per 1,000 starters",1.44,font=2)
label(3,67.4,"Mature skates on 1 January 2024 in the juvenile oxygen model. Each comparison changes station coverage or depth bands.",.88,sub)
line(4,63.75,7,col=teal,lwd=3.5)
label(8,63.75,"Six sites, broad layers",.85,teal,2)
line(29,63.75,32,col=red,lwd=3.5)
label(33,63.75,"10 and 20 m bands",.85,red,2)
line(55,63.75,59,col=ink,lwd=2.7)
label(60,63.75,"Higher productivity",.85)
line(81,63.75,85,col=ink,lwd=2.7,lty=2)
label(86,63.75,"Replacement",.85)
curve_panel <- function(l,relative) {
  x <- function(q) l+(q-10)*.927
  y <- if (relative) function(v) 37.4+(v+24)*.584 else function(v) 37.4+(v+27)*.681
  label(l-2,60.1,if (relative) "A   Change in mature abundance (%)" else
      "B   Difference per 1,000 starting animals",1.03,font=2)
  rect(x(24.2),37.4,x(25.8),57.5,col=yellow,border=NA)
  for (v in if (relative) seq(-20,10,10) else seq(-25,0,5)) {
    line(x(10),y(v),x(52),col=if (v==0) "#829BA6" else rule,lwd=if(v==0) 1.8 else 1)
    label(l-1,y(v),v,.73,sub,adj=1)
  }
  for (u in c("fixed","narrow")) for (r in 0:1) {
    a <- d[d$field==u & d$replacement==r,]
    q <- a$juv_half
    e <- if (relative) 100*a$change/a$n_000 else a$change
    stopifnot(identical(q,seq(10L,52L,3L)))
    col <- if (u=="fixed") teal else red
    lines(x(q),y(e),lty=r+1,lwd=2.8,col=col)
    points(x(q),y(e),pch=if (r) 1 else 16,col=col,cex=.60,lwd=1.2)
  }
  ticks <- c(10,16,25,31,37,43,52)
  label(x(ticks),36.0,ticks,.79,sub,adj=.5)
  label(x(31),33.65,"Juvenile response midpoint (% saturation)",.84,sub,adj=.5)
}
curve_panel(7,TRUE)
curve_panel(55,FALSE)
line(3,31.3,97)
label(3,28.85,"C   Contributions to the change in mature abundance",1.07,font=2)
label(3,26.35,"Original depth layers at the six fixed stations, higher productivity. Values per 1,000 free swimmers at the start of 2014.",.86,sub)
a <- subset(d,field=="fixed" & replacement==0 & juv_half %in% c(25,37,52))
names <- c("Table Head","Swan Basin","WHA","Total")
for (i in 1:3) {
  q <- a[i,]
  v <- unname(as.numeric(q[c("th","sb","wha","change")]))
  x <- function(r) 16.2+(i-1)*28+(r+17)*.88
  y <- c(19.6,16.35,13.1,9.85)
  label(x(-5),23.1,paste0("Midpoint ",q$juv_half,"%"),.90,ink,2,adj=.50)
  if (i==1) for (j in 1:4) label(4,y[j],names[j],.84,ink,if (j==4) 2 else 1)
  line(x(0),8.1,x(0),21.35,col="#8B9FA8",lwd=1.3)
  for (j in 1:4) {
    cl <- if (j==4) navy else if (v[j]>0) teal else red
    line(x(0),y[j],x(v[j]),y[j],col=cl,lwd=if (j==4) 9 else 6)
    label(x(v[j])+sign(v[j])*.7,y[j],sprintf("%+.2f",v[j]),.80,cl,if (j==4) 2 else 1,
          adj=if (v[j]>=0) 0 else 1)
  }
}
line(3,6.9,97)
label(3,4.8,"Differences are relative to the same historical population with the original monthly profiles. Gold marks the reference midpoint.",.81,sub)
label(3,2.4,"Panel C averages each zone’s contribution over all six orders of changing stations. No population size or policy effect is estimated.",.81,sub)
invisible(dev.off())
