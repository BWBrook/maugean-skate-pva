#!/usr/bin/env Rscript
# Rebuild the figure using only small public tables.
source("R/historical_v1.R")
source("R/v1_oxygen.R")
tab <- function(n) read.csv(file.path("docs/evidence/v1-oxygen",paste0(n,".csv")))
matched <- tab("matched-profiles")
panels <- v1_profile_panels(list(forcing=load_v1_monthly_forcing()),matched)
h <- subset(tab("hatch"),panel=="month_layers" & zone=="MH_WHA")
h <- h[order(h$last),]
ink <- "#132F3C"
sub <- "#425F69"
rule <- "#D7E1E4"
teal <- "#006A73"
red <- "#AB4229"
navy <- "#35557E"
line <- function(x,y,x1=x,y1=y,col=rule,lwd=1.2,...) segments(x,y,x1,y1,col=col,lwd=lwd,...)
label <- function(x,y,s,cex=.86,col=ink,font=1,adj=0) {
  text(x,y,s,cex=cex,col=col,font=font,adj=c(adj,.5))
}
dir.create("docs/figures",recursive=TRUE,showWarnings=FALSE)
png("docs/figures/v1-oxygen.png",width=1800,height=1440,res=150,type="cairo",bg="white")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend=1)
plot.new()
plot.window(c(0,100),c(0,80))
label(3,76.7,"Station coverage changes the oxygen seen by the model",1.50,font=2)
label(3,73.5,"Three zone pairs on the same 58 days. Red marks show opposite differences exceeding five saturation points in both layers.",.90,sub)
scatter <- function(name,title,left) {
  d <- v1_layer_pairs(panels[[name]])
  x <- function(v) left+(v+32)*.45
  y <- function(v) 39.2+(v+32)*.335
  sig <- abs(d$mid)>5 & abs(d$deep)>5 & d$opposite
  label(left-2.2,69.1,title,1.02,font=2)
  label(left-2.2,66.55,sprintf("%d pairs on %d days reverse order",
                            sum(sig),length(unique(d$month[sig]))),.87,red)
  rect(x(-32),y(5),x(-5),y(48),col="#FBEFE9",border=NA)
  rect(x(5),y(-32),x(48),y(-5),col="#FBEFE9",border=NA)
  for (v in seq(-20,40,20)) {
    col <- if (v==0) "#96ABB2" else rule
    line(x(v),y(-32),x(v),y(48),col=col)
    line(x(-32),y(v),x(48),y(v),col=col)
    label(x(v),37.75,v,.72,sub,adj=.5)
    label(x(-34),y(v),v,.72,sub,adj=1)
  }
  line(x(-32),y(-24),x(48),y(36),col=ink,lwd=2.0,lty=2)
  points(x(d$deep[!sig]),y(d$mid[!sig]),pch=16,col=adjustcolor(teal,.51),cex=.76)
  points(x(d$deep[sig]),y(d$mid[sig]),pch=21,bg=red,col="#FFFFFF",lwd=.9,cex=1.02)
  label(x(8),35.6,"Difference below 15 m (points)",.86,sub,adj=.5)
  text(left-4.9,y(8),"Difference at 5–15 m (points)",srt=90,cex=.86,col=sub)
}
scatter("day_available","A   All available stations in each layer",8.3)
scatter("day_layers","B   Same six stations in both layers",57)
line(7.5,32.9,11.5,col=ink,lwd=2,lty=2)
label(12.3,32.9,"O1–O4 without injection or clipping. The 5–15 m difference equals 0.75 times the deep difference.",.84,sub)
line(3,30.6,97)
label(3,28.25,"C   Expected hatching in the WHA under the reference egg response",1.07,font=2)
legend_values <- c(mean(h$value_original),mean(h$value_alternative))*100
for (k in 1:2) {
  l <- c(7.7,49)[k]
  cl <- c(navy,red)[k]
  line(l,25.35,l+3,col=cl,lwd=4)
  label(l+3.8,25.35,sprintf("%s   %.1f%% mean",c("Original monthly inputs","Six fixed stations")[k],
                              legend_values[k]),.87,cl,2)
}
dates <- as.Date(paste0(h$last,"-01"))
xp <- function(v) 8.5+86*as.numeric(v-min(dates))/as.numeric(diff(range(dates)))
yp <- function(v) 6+17.6*(v-.15)/.35
for (v in seq(.2,.5,.1)) {
  line(8.5,yp(v),95)
  label(7.5,yp(v),sprintf("%d%%",round(v*100)),.8,sub,adj=1)
}
x <- xp(dates)
stopifnot(all(diff(x)>0),length(x)==115,all(h$value_original>h$value_alternative))
polygon(c(x,rev(x)),c(yp(h$value_original),rev(yp(h$value_alternative))),
        col="#E2EAEE",border=NA)
lines(x,yp(h$value_original),lwd=2.45,col=navy)
lines(x,yp(h$value_alternative),lwd=2.45,col=red)
years <- 2014:2023
label(xp(as.Date(paste0(years,"-07-01"))),5.15,years,.8,sub,adj=.5)
label(3,2.0,"Each point ends a seven-month incubation period. Curves use monthly profiles, 50% deep deposition and 55% benign hatch probability.",.78,sub)
invisible(dev.off())
