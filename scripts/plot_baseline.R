# Figures use only the tracked summaries and oxygen measurements.
root <- "docs/evidence/baseline"
tab <- function(stem) read.csv(file.path(root, paste0(stem, ".csv")))
ink <- "#142F3C"
sub <- "#415E67"
pale <- "#EDF3F3"
rule <- "#CDDCDD"
sea <- "#00746F"
blue <- "#2F537E"
rust <- "#AF4325"
label <- function(x, y, s, size = 1, col = ink, font = 1, adj = 0)
  text(x, y, s, cex = size, col = col, font = font, adj = c(adj,.5))
line <- function(x, y, u, v, col = rule, lwd = 1.6, lty = 1)
  segments(x, y, u, v, col = col, lwd = lwd, lty = lty)
dot <- function(x, y, col, pch = 16, cex = 1.05)
  points(x, y, col = col, pch = pch, cex = cex)
begin <- function(file, title, desc) {
  png(file.path("docs/figures",paste0("baseline-",file,".png")),
      width = 2240, height = 1500, res = 168, type = "cairo")
  par(mar = rep(0,4), family = "sans", col = ink, xpd = NA, lend = "round")
  plot.new()
  plot.window(c(0,100), c(0,67), xaxs = "i", yaxs = "i")
  label(3.6, 63.4, title, 1.48, ink, 2)
  label(3.6, 60.2, desc, .98, sub)
  line(3.6,57.9,96.4,57.9,ink,1.9)
}
finish <- function(note) {
  line(3.6,4.8,96.4,4.8)
  label(3.6,2.7,note,.86,sub)
  invisible(dev.off())
}

eq <- tab("equilibria")
primary <- subset(eq, cap == 13 & maturity == "p_mature" & level == "operational")
stopifnot(nrow(primary) == 4)
primary <- primary[order(primary$curve, primary$locus), ]
traj <- subset(tab("recovery-annual"), shock == "fish" & id %in% primary$id)
r <- subset(tab("recovery"), shock == "fish")
r <- r[match(primary$id,r$id),]
stopifnot(all(r$id == primary$id))

begin("recovery", "Recovery after half the free swimmers are removed",
      "Benign conditions, 13-year age limit and reference maturity. All deposited eggs remain in place.")
colors <- ifelse(primary$curve == "BH", blue, rust)
types <- ifelse(primary$locus == "fertility", 1, 2)
for (i in 1:4) {
  left <- c(4,29,54,76)[i]
  line(left,55.1,left+3.7,55.1,colors[i],4,types[i])
  label(left+4.5,55.1,paste(ifelse(primary$curve[i]=="BH","Beverton-Holt","Ricker"),
                             primary$locus[i],sep="  /  "),.87,ink,2)
}
for (k in 1:2) {
  left <- 8.5 + (k-1)*48
  right <- left+39.8
  x <- function(v) left + (right-left)*v/27
  y <- function(v) 31.2+(v-.5)*40
  label(left-4.9,51.8, c("A   Free swimmers (% of initial)","B   Mature females (% of initial)")[k],1.1,ink,2)
  for (v in seq(.5,.9,.1)) {
    line(left,y(v),right,y(v),if (v==.9) sub else rule,1.4,if (v==.9) 3 else 1)
    label(left-1,y(v),sprintf("%d%%",round(100*v)),.84,sub,adj=1)
  }
  ticks <- c(0,5,10,15,20,25,27)
  label(x(ticks),29.7,ticks,.8,sub,adj=.5)
  label(x(13.5),27.5,"Years since removal",.87,sub,adj=.5)
  for (i in 1:4) {
    a <- traj[traj$id == primary$id[i], ]
    val <- a[[c("free","mature_f")[k]]]
    lines(x(a$year),y(val),col=colors[i],lwd=3.8,lty=types[i])
    dot(right,y(tail(val,1)),colors[i],if (types[i]==1) 16 else 17,.8)
  }
}
line(3.6,25.6,96.4,25.6)
label(3.6,23.4,"C   Equal carrying capacity can support different numbers of mature females",1.04,ink,2)
label(3.6,20.6,"Regulation",.84,sub,2)
label(22,20.6,"Affects",.84,sub,2)
for (i in 1:5) label(c(45,57,70,82,96)[i],20.6,
  c("Mature females","Initial eggs","Free at 27","Females at 27","Time to 90%")[i],.82,sub,2,1)
for (i in 1:4) {
  h <- 17.8-(i-1)*3.15
  if (i%%2==1) rect(3.2,h-1.5,96.7,h+1.5,col=pale,border=NA)
  label(3.6,h,ifelse(primary$curve[i]=="BH","Beverton-Holt","Ricker"),.91,colors[i],2)
  label(22,h,ifelse(types[i]==1,"Egg output","Ages 0-1"),.9)
  label(45,h,round(primary$mature_f[i]),.93,adj=1)
  label(57,h,format(round(primary$eggs[i]),big.mark=","),.93,adj=1)
  label(70,h,sprintf("%.1f%%",100*r$free_27[i]),.93,adj=1)
  label(82,h,sprintf("%.1f%%",100*r$mature_f_27[i]),.93,ink,2,1)
  label(96,h,ifelse(is.na(r$mature_f_90[i]),">27 yr",paste(r$mature_f_90[i],"yr")),.93,adj=1)
}
finish("Initial equilibrium has 10,000 free swimmers. Time to 90% refers to mature females and requires recovery at every subsequent annual census to year 27.")

# Compare reproductive requirements at low density with finite-time change.
q <- tab("renewal")
mech <- c("none","egg","juvenile","both")
labs <- c("Residual fishing only","Egg exposure","Juvenile exposure","Both exposures")
ref <- subset(q,panel=="direct"&series=="chronological"&scenario=="reference")
alt <- subset(q,panel=="direct"&series=="chronological"&scenario=="length_maturity")
ref_id <- subset(primary,curve=="BH"&locus=="fertility")$id
z <- subset(tab("regulated-stress"),id==ref_id & first_profile_year==2012 & year==27)
stopifnot(nrow(z) == 10L, unique(z$id) == ref_id)
z$response[z$response=="fishing"] <- "none"
pull <- function(a,v) a[[v]][match(mech,a$response)]
begin("stress","Replacement and recovery answer different questions",
      "Repeat the 2012-23 monthly oxygen sequence with 0.2% annual residual fishing mortality. Each row specifies the stages affected by low oxygen.")
compare <- function(top, title, desc, key, tick, v1, v2, ref, fmt, captions, values) {
  x <- function(v) 25 + (v-min(tick))/diff(range(tick))*49
  label(3.6,top,title,1.11,ink,2)
  label(3.6,top-2.6,desc,.90,sub)
  for (j in 1:2) {
    x0 <- c(4.2,33.5)[j]
    dot(x0,top-5.3,c(sea,rust)[j],c(16,17)[j])
    label(x0+1.2,top-5.3,key[j],.88,ink,2)
    label(c(84.5,95.8)[j],top-7.3,captions[j],.82,sub,2,1)
  }
  at <- top - 9.3 - (0:3)*3.35
  line(x(tick),at[4]-1.4,x(tick),at[1]+1.4)
  label(x(tick),at[4]-2.6,values,.83,sub,adj=.5)
  line(x(ref),at[4]-1.4,x(ref),at[1]+1.4,blue,2.3,3)
  for (i in 1:4) {
    label(3.6,at[i],labs[i],.91)
    line(x(v1[i]),at[i],x(v2[i]),at[i],"#799095",3)
    dot(x(v1[i]),at[i],sea,16,1.12)
    dot(x(v2[i]),at[i],rust,17,1.12)
    label(84.5,at[i],sprintf(fmt,v1[i]),.95,sea,2,1)
    label(95.8,at[i],sprintf(fmt,v2[i]),.95,rust,2,1)
  }
}
compare(55.1,"A   Potential hatchlings needed per breeding female per year at low density",
  "The dotted line marks 13.2 potential hatchlings before oxygen losses. Points give the replacement threshold.",
  c("Reference maturity","Length-based maturity"),6:14,
  pull(ref,"yield_star"),pull(alt,"yield_star"),13.2,"%.2f",c("Reference","Length-based"),6:14)
line(3.6,30.2,96.4,30.2)
compare(27.7,"B   Mature females after 27 years as a percentage of the benign equilibrium",
  "Reference maturity and Beverton-Holt feedback on fertility. Start with either half or all of every cohort, including eggs.",
  c("Start at 50%","Start at 100%"),seq(30,100,10),
  100*pull(subset(z,initial==.5),"mature_f"),100*pull(subset(z,initial==1),"mature_f"),
  50,"%.1f%%",c("From 50%","From 100%"),paste0(seq(30,100,10),"%"))
finish("The lower dotted line marks the depleted starting level. The model assigns no probabilities to these scenarios.")

# Environmental checks. A month in the raster is a profile summary.
begin("oxygen", "Do intact years capture long spells of low oxygen?",
      "Monthly saturation deeper than 15 m. Whole years keep the sequence intact. Shuffled months preserve season, depth and zone together.")
f <- read.csv("data/historical-forcing-monthly-2011-2025.csv")
deep <- subset(f,zone!="Harbour_All"&depth_stratum==">15m"&year %in% 2012:2023)
label(3.6,55.2,"A   Deep-water profiles",1.08,ink,2)
for (i in 1:3) {
  x0 <- c(44,61,78)[i]
  rect(x0,54.5,x0+1.6,55.9,col=c(rust,"#F0B757","#A0D3D4")[i],border=NA)
  label(x0+2.4,55.2,c("Below 30%","30 to <40%","40% or more")[i],.87)
}
a <- 18.8
width <- (96.4-a)/144
for (j in 1:3) {
  v <- deep[deep$zone == c("MH_TableHead","MH_SwanBasin","MH_WHA")[j], ]
  values <- v$do_pct_fused[order(v$year,v$month)]
  stopifnot(length(values) == 144)
  h <- 51.0-(j-1)*3.6
  label(3.6,h,c("Table Head","Swan Basin","WHA")[j],.93)
  rect(a+(0:143)*width,h-1.42,a+(1:144)*width,h+1.42,
       col=ifelse(values < 30,rust,ifelse(values<40,"#F0B757","#A0D3D4")),border=NA)
}
line(a+width*12*(1:11),42.2,a+width*12*(1:11),52.5,"white",2)
label(a+width*(6+12*(0:11)),40.6,2012:2023,.85,sub,adj=.5)
line(3.6,38.5,96.4,38.5)
label(3.6,36.1,"B   Errors in withheld years",1.08,ink,2)
label(3.6,33.5,"Lower is better in both columns. Each comparison averages over three zones within years, then over years.",.91,sub)
dot(4.2,30.8,sea,16)
label(5.4,30.8,"Intact years",.88,ink,2)
dot(18,30.8,blue,17)
label(19.2,30.8,"Shuffled months",.88,ink,2)
label(47,30.8,"Change between months",.92,ink,2,.5)
label(80.4,30.8,"Longest run below 40%",.92,ink,2,.5)
label(47,28.6,"Mean absolute error, percentage points",.78,sub,adj=.5)
label(80.4,28.6,"Ranked probability score, months",.78,sub,adj=.5)
a <- subset(tab("oxygen-scores"),scope=="zone_average" & layer==">15m" &
              calendar=="Jan" & threshold==40)
a <- a[match(paste(rep(c("leave_one","past_only"), each=3), c("direct","common","matched")),
             paste(a$rule,a$panel)), ]
stopifnot(nrow(a)==6L,!anyNA(a))
at <- c(23.6,21,18.4,13.15,10.55,7.95)
label(3.6,26.1,"Train on all other years",.87,sub,2)
label(3.6,15.7,"Train on earlier years only",.87,sub,2)
for (i in 1:6) {
  label(4.7,at[i],c("All sites, 2012-23","All sites, 2014-23","Six sites, 2014-23")[(i-1)%%3+1],.88)
  label(29,at[i],paste(a$years[i],"yr"),.82,sub,adj=1)
}
for (j in 1:2) {
  x0 <- c(32,65.5)[j]
  span <- if (j==1) c(0,5) else c(.75,1.5)
  xy <- function(v) x0+20*(v-span[1])/diff(span)
  ticks <- if (j==1) 0:5 else seq(.75,1.5,.25)
  line(xy(ticks),6.7,xy(ticks),24.9)
  label(xy(ticks),26.1,ticks,.76,sub,adj=.5)
  u <- if (j==1) a$jump_mae_block else a$crps_block
  v <- if (j==1) a$jump_mae_shuffle else a$crps_shuffle
  line(xy(u),at,xy(v),at,"#799095",2.8)
  dot(xy(u),at,sea,16,1.05)
  dot(xy(v),at,blue,17,1.05)
  label(x0+25.6,at,sprintf("%.2f",u),.86,sea,2,1)
  label(x0+30.7,at,sprintf("%.2f",v),.86,blue,2,1)
}
finish("Years count held-out calendar years. The six-site comparison uses the same stations for both depth layers. Monthly profiles cannot resolve daily events.")
