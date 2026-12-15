#!/usr/bin/env Rscript
# Rebuild the three figures directly from the compact evidence tables.
get_table <- function(dir,name) read.csv(file.path("docs/evidence",dir,paste0(name,".csv")))
forecast <- get_table("v1-hindcast","assessment")
gof <- get_table("v1-hindcast","gof/tests")
score <- get_table("v1-hindcast","scores")
estimate <- get_table("ckmr-freeze","predictions")
background <- get_table("v1-diagnostics","background")

ink <- "#132F3C"
sub <- "#435F68"
rule <- "#D6E1E4"
teal <- "#006A73"
red <- "#AD442A"
gold <- "#F4D7A0"
navy <- "#35557E"
start <- function(name) {
  dir.create("docs/figures",recursive=TRUE,showWarnings=FALSE)
  png(file.path("docs/figures",paste0(name,".png")),width=1800,height=1152,res=150,
      type="cairo",bg="white")
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend=1)
  plot.new()
  plot.window(c(0,100),c(0,64))
}
label <- function(x,y,s,cex=.86,col=ink,font=1,adj=0) {
  text(x,y,s,cex=cex,col=col,font=font,adj=c(adj,.5))
}
line <- function(x,y,x1=x,y1=y,col=rule,lwd=1.2) segments(x,y,x1,y1,col=col,lwd=lwd)
interval <- function(x,y,r,col,wide=TRUE) {
  line(x(if (wide) r$p025 else r$p05),y,x(if (wide) r$p975 else r$p95),y,col,1.35)
  line(x(r$p25),y,x(r$p75),y,col,6)
  points(x(r$p50),y,pch=21,cex=1.13,bg=col,col="white",lwd=1.35)
}
start("v1-hindcast")
a <- subset(forecast,metric=="count")
years <- 2023:2025
names <- c("mixture","constant","walk")
stopifnot(all(subset(a,model=="mixture")$observed>subset(a,model=="mixture")$p50))
label(3,60.4,"All three later catches exceeded the mixture median",1.54,font=2)
label(3,57.2,"Macquarie Harbour   /   Retrospective forecasts from 2014, 2021 and 2022 plus tag histories   /   Six-survey fit checks",.88,sub)
line(3,54.7,97)
label(3,51.65,"A   Forecasts of filtered survey counts",1.05,font=2)
label(3,48.6,"Bars show the central 50% and 95%. Dots mark medians.",.79,sub)
line(3.5,44.4,y1=46.8,col=red,lwd=2.6)
label(4.7,45.6,"Observed count",.78,red,font=2)
label(51.5,45.6,"Skates caught",.78,sub,adj=1)
x <- function(n) 15.9+n/310*35.6
for (n in seq(0,300,50)) {
  line(x(n),11.3,y1=43.25,col=rule,lwd=1)
  label(x(n),9.8,n,.73,sub,adj=.5)
}
for (i in seq_along(years)) {
  u <- subset(a,year==years[i])
  r <- u[match(names,u$model),]
  stopifnot(!anyNA(r$p50),length(unique(r$observed))==1L)
  yy <- 39.6-10.9*(i-1)
  b <- r$observed[1]
  label(3,yy+2.4,years[i],.85,font=2)
  label(x(b),yy+2.4,b,.84,red,2,.5)
  for (j in 1:3) {
    y <- yy-2.58*(j-1)
    label(3,y,c("Mixture","Constant","Walk")[j],.77,if (j==1) teal else sub,if (j==1) 2 else 1)
    interval(x,y,r[j,],c(teal,navy,"#71828B")[j])
  }
  line(x(b),yy-6.1,y1=yy+1.05,col=red,lwd=2.3)
}
line(54.2,9,54.2,52.6)
label(57,51.65,"B   Fit to the whole record",1.05,font=2)
label(57,48.6,"Refitted bootstrap tail probabilities",.79,sub)
rect(57,44.9,58.6,46.45,col="#F8DED5",border=NA)
label(59.3,45.6,"Below 0.05",.77,red,2)
rect(73.9,44.9,75.5,46.45,col="#D7ECEA",border=NA)
label(76.2,45.6,"At least 0.05",.77,teal,2)
cx <- c(71.9,79.1,86.3,93.5)
label(cx,41.8,c("Base","More","Longer","Survey"),.735,sub,2,.5)
label(cx,39.9,c("case","noise","event","only"),.735,sub,2,.5)
h <- c("H0","HE","HJ","HM","HQ","HA","HX")
labs <- c("Neutral","Egg","Juvenile","Movement","Availability","Adult event","Mixed")
for (i in seq_along(h)) {
  y <- 36.65-(i-1)*3.75
  label(57,y,labs[i],.75)
  rows <- gof[gof$hyp==h[i],]
  for (k in seq_along(cx)) {
    p <- rows$p[rows$case==c("reference","diffuse","jan_jul","survey_only")[k]]
    if (length(p)==0L) {
      label(cx[k],y,"–",.76,sub,adj=.5)
    } else {
      rect(cx[k]-3.47,y-1.745,cx[k]+3.47,y+1.745,
           col=if (p<.05) "#F8DED5" else "#D7ECEA",border=NA)
      label(cx[k],y,sprintf("%.4f",p),.716,if (p<.05) "#90351F" else "#005A60",2,.5)
    }
  }
}
label(57,10.3,"Longer event runs through July instead of April.",.74,sub)
line(3,7.8,97)
v <- subset(score,model=="mixture" & input=="survey_and_tags")
label(3,5.5,sprintf("A   The constant rate gave the observed count block %.2f times the mixture’s probability. The walk used a variable log rate.",
                     exp(-v$counts_vs_constant)),.755,sub)
label(3,2.95,"B   Each test fixes survey variation and timing. Neutral and movement share a test. Dashes indicate no adult event in the model.",.755,sub)
invisible(dev.off())

start("v1-conditioning")
label(3,60.4,"Two assumptions shape the adult population estimates",1.5,font=2)
label(3,57.2,"Macquarie Harbour   /   Eleven November censuses, 2014–24   /   Conditional projections before external comparison",.89,sub)
line(3,54.7,97)
label(3,51.6,"A   What did the 2014 estimate count?",1.04,font=2)
label(3,48.5,"Mean mature abundance on a logarithmic scale",.8,sub)
label(3,46.1,"Median with central 50% and 90% intervals",.8,sub)
x <- function(n) 16+log(n/150)/log(4000/150)*29
for (v in c(200,400,800,1600,3200)) {
  line(x(v),12.4,y1=40.2,lwd=1)
  label(x(v),10.95,prettyNum(v,big.mark=","),.73,sub,adj=.5)
}
for (i in 1:2) {
  a <- subset(estimate,hyp=="mixture" & target=="adult_arithmetic" &
                mapping==c("all","gear")[i])
  col <- c(teal,navy)[i]
  label(3,42.2-(i-1)*15.55,c("All free swimmers","Skates at least 550 mm long")[i],.87,col,2)
  for (k in 1:3) {
    r <- a[a$conditioning==c("prior","survey","posterior")[k],]
    y <- 38.5-(k-1)*4.3-(i-1)*15.55
    label(3,y,c("Prior","Surveys","With tags")[k],.8,if (k==3) col else sub,if (k==3) 2 else 1)
    interval(x,y,r,if (k==3) col else "#8298A0",FALSE)
    label(48,y,prettyNum(round(r$p50),big.mark=","),.8,if (k==3) col else sub,if (k==3) 2 else 1,1)
  }
}
line(50.5,9,50.5,52.5)
label(53.5,51.6,"B   How productive was the population?",1.04,font=2)
label(53.5,48.5,"Probability of fewer adults in 2024 than in 2014",.8,sub)
label(53.5,46.1,"Each band shows a contribution to the total.",.8,sub)
rect(53.5,41.6,55.3,43.3,col=teal,border=NA)
label(56.1,42.45,"Replacement",.79,sub)
rect(72.7,41.6,74.5,43.3,col=gold,border=NA)
label(75.4,42.45,"Higher productivity",.79,sub)
x <- function(p) 65+31*p
for (tick in seq(0,1,.25)) {
  line(x(tick),21.5,y1=39.8,lwd=1)
  label(x(tick),20.1,paste0(100*tick,"%"),.73,sub,adj=.5)
}
for (i in 1:3) {
  z <- subset(background,hyp=="mixture" & conditioning==c("prior","survey","posterior")[i])
  r <- z$decline_mass[z$replacement==1]
  b <- sum(z$decline_mass)
  y <- 36.75-(i-1)*6.2
  label(53.5,y,c("Prior","Surveys","With tags")[i],.8,ink,if (i==3) 2 else 1)
  rect(x(0),y-1.8,x(r),y+1.8,col=teal,border=NA)
  rect(x(r),y-1.8,x(b),y+1.8,col=gold,border=NA)
  label(x(r)-.9,y,sprintf("%.1f",100*r),.77,"white",2,1)
  label(x(b)+.65,y,sprintf("%.1f%%",100*b),.78,ink,2)
}
z <- subset(background,hyp=="mixture" & conditioning=="posterior" & replacement==0)
label(53.5,16.1,"Every replacement trajectory declined after the",.79,sub)
label(53.5,13.8,"additional historical hazards. Under the higher",.79,sub)
label(53.5,11.5,sprintf("setting, the chance of decline was %.1f%%.",100*z$pr_decline),.79,sub)
line(3,7.8,97)
label(3,5.5,"A   Both scale interpretations give identical survey likelihoods. The cut at 550 mm is a proxy for unknown inclusion.",.76,sub)
label(3,2.95,"B   Replacement means one expected daughter per female before added losses. The other setting gives 1.97 daughters.",.76,sub)
invisible(dev.off())

start("v1-surveys")
season <- read.csv("data/historical-seasonal-cpue.csv")
bounds <- subset(get_table("v1-diagnostics","within-class-bounds"),
                 sex=="F" & bin_halfwidth==5 & cut_mm==700)
cdf <- subset(get_table("v1-diagnostics","within-class"),
              sex=="F" & cv==0 & cut_mm==700 & hyp=="mixture")
female <- merge(bounds,cdf,by="year")
stopifnot(nrow(female)==6L,all(female$prop_max<female$average),
          sum(female$prop_max<female$minimum)==5L)
label(3,60.4,"The annual totals conceal two patterns",1.59,font=2)
label(3,57.2,"Macquarie Harbour   /   Repeat surveys in winter and spring   /   Lengths within the larger size class",.9,sub)
line(3,54.7,97)
label(3,51.6,"A   Winter and spring changed places",1.05,font=2)
label(3,48.5,"Skates per net-hour, mean and reported SE",.81,sub)
label(52.5,51.6,"B   The model expects more mid-sized females",1.02,font=2)
label(52.5,48.5,"Fraction below 700 mm among females ≥600 mm",.81,sub)
line(49,9.1,49,52.5)
x <- function(r) 10.5+35*r/.4
z <- function(p) 54+36*p
for (q in seq(0,.4,.1)) {
  line(x(q),12.6,y1=41,lwd=1)
  label(x(q),11.2,sprintf("%.1f",q),.755,sub,adj=.5)
}
for (q in seq(0,1,.2)) {
  line(z(q),12.6,y1=41,lwd=1)
  label(z(q),11.2,paste0(100*q,"%"),.75,sub,adj=.5)
}
points(c(11,24),rep(44.8,2),pch=c(16,17),col=c(navy,red),cex=1.21)
label(12.1,44.8,"Winter",.82,navy,2)
label(25.2,44.8,"Spring",.82,red,2)
line(53.5,44.8,56,col=red,lwd=6)
label(56.9,44.8,"Observed",.76,red,2)
points(69,44.8,pch=16,cex=1.2,col=teal)
label(70.1,44.8,"Fitted mean",.76,teal,2)
line(83.1,44.8,85.8,col="#9CB5BA",lwd=4.6)
label(86.6,44.8,"Grid range",.76,sub,2)
for (i in seq_len(nrow(female))) {
  r <- female[i,]
  y <- 38.7-(i-1)*4.76
  label(3,y,r$year,.83,ink,2)
  line(9.3,y-2.38,46,y-2.38,rule,.67)
  line(53,y-2.38,97,y-2.38,rule,.67)
  d <- subset(season,year==r$year)
  d <- d[match(c("Winter","Spring"),d$season),]
  yy <- y+c(.69,-.69)
  col <- c(navy,red)
  val <- d$mean_net_hour
  line(x(val-d$se_net_hour),yy,x(val+d$se_net_hour),yy,col,1.55)
  points(x(val),yy,pch=c(16,17),cex=1.11,col=col)
  line(z(r$minimum),y,z(r$maximum),y,"#B6CACD",4.4)
  points(z(r$average),y,pch=21,bg=teal,col="white",lwd=1.3,cex=1.26)
  # Point when the bounds coincide. Use a short horizontal interval otherwise.
  line(z(r$prop_min),y,z(r$prop_max),y,red,6)
  points(z(c(r$prop_min,r$prop_max)),c(y,y),pch=16,col=red,cex=.7)
  n <- if (r$n_min==r$n_max) r$n_min else paste0(r$n_min,"–",r$n_max)
  label(97,y,paste0("n ",n),.71,sub,adj=1)
}
line(3,7.8,97)
label(3,5.5,"A   Winter and spring were the only seasons sampled in all six years. The survey sites and dates within each season can differ.",.75,sub)
label(3,2.95,"B   Red spans possible bin assignments. The grey line spans model expectations at fixed length for age. Neither is a sampling interval.",.75,sub)
invisible(dev.off())
