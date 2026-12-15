#!/usr/bin/env Rscript
# Only the committed, compact tables are needed to redraw this figure.
folder <- "docs/evidence/v1-audit"
a <- read.csv(file.path(folder,"ablation.csv"))
p <- read.csv(file.path(folder,"power.csv"))
dir.create("docs/figures",recursive=TRUE,showWarnings=FALSE)
png("docs/figures/v1-audit.png",width=1800,height=1062,res=150,type="cairo",bg="white")
par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend=1)
plot.new()
plot.window(c(0,100),c(0,59))
ink <- "#122D3B"
sub <- "#405963"
rule <- "#D7E2E5"
blue <- "#006C77"
rust <- "#AA4936"
label <- function(x,y,s,cex=.86,col=ink,font=1,adj=0) {
  text(x,y,s,cex=cex,col=col,font=font,adj=c(adj,.5))
}
label(3,55.4,"Which explanations can six surveys distinguish?",1.57,font=2)
label(3,52.25,"Synthetic Macquarie Harbour histories   /   2014 and 2021–25   /   percentages across simulated datasets",
      .9,sub)
segments(3,49.8,97,49.8,col=rule,lwd=1.3)
label(3,46.8,"A   False attribution to early survival",1.04,font=2)
label(3,43.8,"How often did HE or HJ receive the most support",.83,sub)
label(3,41.6,"when neither process varied with oxygen?",.83,sub)
pt <- function(x,y,col) points(x,y,pch=21,cex=1.36,bg=col,col="white",lwd=1.3)
pt(3.65,38.2,rust)
label(5.2,38.2,"Retention midpoint only",.77,sub)
pt(24.35,38.2,blue)
label(25.9,38.2,"+ slope and productivity",.77,sub)
lo <- 19
hi <- 44.3
x <- function(value) lo+(hi-lo)*value
for (tick in seq(0,1,.25)) {
  segments(x(tick),13,x(tick),34.7,col=rule,lwd=1)
  label(x(tick),11.55,round(100*tick),.73,sub,adj=.5)
}
cases <- c("H0","retention580","retention600","steep","steep_repeat","flat_H0")
labs <- c("Reference","Midpoint 580 mm","Midpoint 600 mm","Steep selectivity","Off-grid steep","Replacement")
for (j in seq_along(cases)) {
  b <- a[a$case==cases[j],]
  mid <- b$estimate[b$method=="midpoint_only"]
  joint <- b$estimate[b$method=="both"]
  y <- 33.2-(j-1)*3.75
  label(3,y,labs[j],.75)
  segments(x(mid),y,x(joint),y,col="#A1B8BC",lwd=2.2)
  pt(x(mid),y,rust)
  pt(x(joint),y,blue)
  if (j>=4) {
    label(x(mid)+1.1,y,sprintf("%.1f",100*mid),.72,rust,2)
    label(x(joint)-1.1,y,sprintf("%.1f",100*joint),.72,blue,2,1)
  }
}
segments(48.5,10.8,48.5,47.8,col=rule,lwd=1.25)
label(51.3,46.8,"B   Rejection of each fitted hypothesis",1.04,font=2)
label(51.3,43.8,"The true process varies by row. Darker cells indicate",.83,sub)
label(51.3,41.6,"more frequent rejection at the 5% threshold.",.83,sub)
hyp <- c("H0","HE","HJ","HA","HM","HQ","HX")
names <- c("Neutral","Egg","Juvenile","Adult event","Movement","Availability","Mixed")
cx <- 64.5+(0:6)*4.9
cy <- 33.65-(0:6)*3.42
shade <- colorRampPalette(c("#F1F6F6","#CAE4E2","#70B8B7","#167980","#064352"))(101)
label(51.3,37.55,"Generated",.77,sub,2)
label(cx,37.55,hyp,.79,sub,2,.5)
for (i in 1:7) {
  label(51.3,cy[i],names[i],.75)
  for (j in 1:7) {
    z <- round(100*p$estimate[p$case==hyp[i] & p$hyp==hyp[j]])
    rect(cx[j]-2.36,cy[i]-1.63,cx[j]+2.36,cy[i]+1.63,col=shade[z+1],
         border=if (i==j) blue else NA,lwd=1.45)
    label(cx[j],cy[i],z,.83,if (z>=58) "white" else ink,if (i==j) 2 else 1,.5)
  }
}
segments(3,9.15,97,9.15,col=rule,lwd=1.3)
label(3,7.35,"A   200 paired datasets per row. The first experiment included focal site shares.",.77,sub)
label(3,5.05,"B   100 datasets per row, 249 refits per test. Outlined cells match the generator. H0 and HM share a test",.77,sub)
label(3,2.8,"      because site shares were excluded. Generating effects and observation assumptions differ between panels.",.77,sub)
invisible(dev.off())
