#!/usr/bin/env Rscript
# Check the digital readings of Moreno et al. (2020), Fig. 5 against
# each other and pp. 16, 18 and 20-22, without fitting a depth model.
root <- "docs/evidence/v1-oxygen"
a <- read.csv(file.path(root,"egg-depth-tows.csv"))
b <- read.csv(file.path(root,"egg-depth-cases.csv"))
stopifnot(identical(a$bin_centre_m,seq(2L,50L,2L)),
          identical(b$bin_centre_m,seq(2.5,40,2.5)),
          all(a$tows>=a$positive_tows),all(a$positive_tows>=0),
          all(b$eggs_and_cases>=0),max(b$eggs_and_cases)==40L,
          b$bin_centre_m[which.max(b$eggs_and_cases)]==7.5)
# Keep the differences from the reported text visible. They cannot be
# allocated to actual depths without the original tow records.
nt <- 275L
ne <- 99L
missing_tows <- nt-sum(a$tows)
missing_cases <- ne-sum(b$eggs_and_cases)
stopifnot(missing_tows==3L,missing_cases==2L,sum(a$positive_tows)==50L)
a$band <- cut(a$bin_centre_m,c(0,5,15,Inf),labels=c("0-5","5-15",">15"))
by_depth <- aggregate(cbind(tows,positive_tows)~band,a,sum)
by_depth$positive_fraction <- with(by_depth,positive_tows/tows)
stopifnot(all(by_depth$tows==c(26,162,84)),all(by_depth$positive_tows==c(2,27,21)))
print(by_depth,digits=4,row.names=FALSE)
band <- a$bin_centre_m %in% 18:22
stopifnot(sum(a$tows[band])==50L,sum(a$positive_tows[band])==17L,
          sum(a$tows[!band & a$bin_centre_m>15L])==34L,
          sum(a$positive_tows[!band & a$bin_centre_m>15L])==4L)
# IF the figure is a subset with three additional zero tows, exhaust
# the ten possible allocations across the three broad depth categories.
rest <- expand.grid(shallow=0:3,mid=0:3)
rest$deep <- missing_tows-rest$shallow-rest$mid
rest <- as.matrix(rest[rest$deep>=0,])
fr <- apply(rest,1,function(m) by_depth$positive_tows/(by_depth$tows+m))
stopifnot(ncol(fr)==10L,all(fr[3,]>fr[2,]),all(fr[2,]>fr[1,]))
print(apply(fr,1,range),digits=4)
# Panel B centres differ from those in panel A. Its 15 m bin can
# contribute on either side of 15 m. Keep the two extra cases free.
deep <- sum(b$eggs_and_cases[b$bin_centre_m>15])
cross <- sum(b$eggs_and_cases[b$bin_centre_m==15])
stopifnot(deep==30L,cross==7L)
cat("Conditional bounds on deep case counts including two unlocated:",deep,
    "to",deep+cross+missing_cases,"of",ne,"\n")
# The V1 historical projector uses only two of the three measured
# strata for its biological oxygen responses. Check the omitted layer.
x <- read.csv("data/historical-forcing-monthly-2011-2025.csv")
x <- subset(x,year %in% 2014:2023 & zone!="Harbour_All")
stopifnot(nrow(x)==1080L,all(table(x$zone,x$depth_stratum)==120L),
          all(x$primary_sat_source=="direct_sonde_odosat_aug2024"),
          !anyDuplicated(x[c("zone","year","month","depth_stratum")]),
          sum(x$do_pct_fused>100)==34L,all(x$depth_stratum[x$do_pct_fused>100]=="0-5m"))
v <- with(x,tapply(do_pct_fused,list(zone,depth_stratum),median))
stopifnot(all(v[,"0-5m"]>v[,"5-15m"]),all(v[,"5-15m"]>v[,">15m"]))
print(v[,c("0-5m","5-15m",">15m")],digits=7)
cat("Verified both histograms, conditional allocations and the three measured layers.\n")
