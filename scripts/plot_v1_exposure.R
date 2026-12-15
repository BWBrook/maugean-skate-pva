#!/usr/bin/env Rscript
# Conditional, finite differences in the historical juvenile model.
d <- read.csv("docs/evidence/v1-oxygen/sensitivity/depth-seasons.csv")
d <- subset(d,response=="symmetric")
stopifnot(nrow(d)==270L,all(d$gap>0),all(d$season=="warm"))
a <- subset(d,replacement==0)
b <- subset(d,replacement==1)
at <- which(a$warm_zone!=b$warm_zone)
stopifnot(all(a[c("juv_half","mid_weight","panel")]==b[c("juv_half","mid_weight","panel")]),
          length(at)==1L,a$panel[at]=="fixed",a$mid_weight[at]==.65,
          a$juv_half[at]==52,a$warm_zone[at]=="SB",b$warm_zone[at]=="TH")
ink <- "#132F3C"
sub <- "#425F69"
rule <- "#D7E1E4"
teal <- "#006763"
sand <- "#F9EBCB"
colour <- c(WHA="#A8452C",TH="#365781",SB=teal)
zone <- c(WHA="W",TH="T",SB="S")
mid <- seq(10,52,3)
label <- function(x,y,s,cex=.84,col=ink,font=1,adj=0)
  text(x,y,s,cex=cex,col=col,font=font,adj=c(adj,.5))
line <- function(x,y,x1=x,y1=y,col=rule,lwd=1.2,...)
  segments(x,y,x1,y1,col=col,lwd=lwd,...)
x <- function(m) 26.4+1.60*(m-10)
y <- function(v) 12.5+41*v
dir.create("docs/figures",showWarnings=FALSE,recursive=TRUE)
png("docs/figures/v1-exposure.png",width=1800,height=1458,res=150,type="cairo",bg="white")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend=1)
plot.new()
plot.window(c(0,100),c(0,81))
label(3,77.7,"The strongest juvenile response shifts between zones",1.49,font=2)
label(3,74.3,"The model shifts oxygen in both layers by ±2 saturation points in one zone and season at a time, over 2014–23.",.90,sub)
label(3,70.3,"A   Zone with the largest warm-season response",1.06,font=2)
for (j in 1:3) {
  xx <- c(55,69,83.5)[j]
  rect(xx,69.1,xx+2.5,71.5,col=colour[j],border=NA)
  label(xx+1.25,70.3,zone[j],.79,"white",2,.5)
  label(xx+3.3,70.3,c("WHA","Table Head","Swan Basin")[j],.82)
}
label(3,66.8,"Profiles",.82,sub,2)
label(22.2,66.8,"Mid-layer weight",.82,sub,2,1)
label(x(31),66.8,"Juvenile response midpoint (% saturation)",.86,sub,2,.5)
label(x(mid),64.25,mid,.80,sub,adj=.5)
for (i in 1:3) {
  top <- 61.5-(i-1)*8.18
  label(3,top-2.45,c("Original","Six, broad","Six, narrow")[i],.91,font=2)
  for (j in 1:3) {
    pm <- c("original","fixed","narrow")[i]
    wt <- c(.65,.50,.35)[j]
    q <- a[a$panel==pm & a$mid_weight==wt,]
    stopifnot(all(q$juv_half==mid))
    yy <- top-(j-1)*2.45
    label(21.7,yy,sprintf("%d%%",round(100*wt)),.82,sub,adj=1)
    xx <- x(mid)
    rect(xx-2.31,yy-1.16,xx+2.31,yy+1.16,col=colour[q$warm_zone],border=NA)
    lab <- zone[q$warm_zone]
    if (i==2 && j==1) lab[15] <- "S*"
    label(xx,yy,lab,.76,"white",2,.5)
  }
}
label(3,36.9,"* At replacement productivity, Table Head leads in this cell. The two productivity settings agree in the other 134 cells.",.82,sub)
line(3,34.8,97)
label(3,32.1,"B   How much larger is the strongest response in November–April than in May–October?",1.02,font=2)
label(3,26.2,"Difference in",.86,sub)
label(3,24.15,"annual log points",.86,sub)
line(4,16.7,4,21.3,col="#9CB2BD",lwd=4)
points(4,19,pch=16,col=ink,cex=.78)
label(5.4,20.2,"Full range",.8,sub)
label(5.4,17.9,"Grid median",.8,sub)
rect(x(25)-1.7,y(0),x(25)+1.7,y(.45),col=sand,border=NA)
for (v in seq(0,.40,.1)) {
  line(x(10)-2.3,y(v),x(52)+2.3,col=if (v==0) "#758F99" else rule)
  label(22.2,y(v),sprintf("%.1f",v),.77,sub,adj=1)
}
for (m in mid) {
  u <- d$gap[d$juv_half==m]
  stopifnot(length(u)==18L)
  line(x(m),y(min(u)),x(m),y(max(u)),col="#9CB2BD",lwd=4.6)
  points(x(m),y(median(u)),pch=16,col=ink,cex=.80)
}
label(x(mid),10.65,mid,.80,sub,adj=.5)
label(x(31),8.25,"Juvenile response midpoint (% saturation)",.86,sub,2,.5)
line(3,6.45,97)
label(3,4.6,"Gold marks the reference midpoint. Each range spans three profile panels, three depth weights and two productivity settings.",.80,sub)
label(3,2.35,"Each season uses the largest response across three zones. Within a given zone the cool-season response can be larger.",.80,sub)
invisible(dev.off())
