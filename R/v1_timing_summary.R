# Compact output of the two-order calculation. Save all endpoint pairs
# and both paths for the strongest whole-decade cell in each season.
.v1_time_ids <- c("component","state","hyp","replacement","window","egg_half",
                  "juv_half","excess","panel","weight","clock")
.v1_time_groups <- c("hj","original","fixed","narrow")
.v1_time_results <- file.path(.v1_time_root,"timing")
v1_time_id <- function(q) paste(q$component,q$state,q$panel,q$weight,q$clock)
v1_time_blocks <- function(q) {
  id <- v1_time_id(q)
  group <- cumsum(c(TRUE,head(id,-1)!=tail(id,-1)))
  start <- which(!duplicated(group))
  stopifnot(!anyDuplicated(id[start]),!anyDuplicated(q[c(.v1_time_ids,"cell")]))
  lab <- ifelse(q$hyp=="HJ","hj",q$panel)
  out <- lapply(.v1_time_groups,function(g) {
    r <- q[lab==g,]
    cells <- if (g=="hj") .v1_hj_units else .v1_egg_units
    ij <- matrix(seq_len(nrow(r)),ncol=length(cells),byrow=TRUE)
    stopifnot(all(t(matrix(r$cell,ncol=length(cells),byrow=TRUE))==cells),
       all(apply(matrix(v1_time_id(r),ncol=length(cells),byrow=TRUE),1,
                 function(v) length(unique(v))==1L)))
    pair <- function(nm) {
      z <- matrix(r[[nm]][ij],nrow=nrow(ij))
      colnames(z) <- paste0(nm,"_",cells)
      z
    }
    endpoints <- data.frame(r[ij[,1],.v1_time_ids],pair("minus"),pair("plus"),row.names=NULL)
    # Include all ties to numerical resolution, with no zone tiebreak.
    picks <- v1_time_best(endpoints,cells)
    key <- paste(v1_time_id(picks),picks$cell)
    idx <- match(key,paste(v1_time_id(r),r$cell))
    stopifnot(!anyNA(idx),max(abs(picks$response-r$response[idx]))<1e-10)
    years <- data.frame(picks,r[idx,c(.v1_fyears,.v1_ryears)],row.names=NULL)
    list(endpoints=endpoints,years=years)
  })
  names(out) <- .v1_time_groups
  out
}

v1_time_best <- function(q,cells) {
  stopifnot(!anyDuplicated(v1_time_id(q)))
  a <- as.matrix(q[paste0("minus_",cells)])
  b <- as.matrix(q[paste0("plus_",cells)])
  stopifnot(all(b>=a-1e-10),min(a)>0)
  g <- 5*log(b/a)
  half <- length(cells)/2
  one <- function(idx,s) {
    z <- g[,idx,drop=FALSE]
    top <- apply(z,1,max)
    pick <- which(abs(z-top)<=1e-10,arr.ind=TRUE)
    pick <- pick[order(pick[,1],pick[,2]),,drop=FALSE]
    i <- pick[,1]
    data.frame(q[i,.v1_time_ids],season=s,cell=cells[idx[pick[,2]]],
               response=z[pick],row.names=NULL)
  }
  rbind(one(1:half,"warm"),one(1:half+half,"cool"))
}

v1_year_detail <- function(y) {
  f <- as.matrix(y[.v1_fyears])
  r <- as.matrix(y[.v1_ryears])
  total <- y$response
  stopifnot(min(f,r)>=0,all(total>0),max(abs(rowSums(f)-total),abs(rowSums(r)-total))<1e-9,
            max(abs(f[y$hyp!="HJ",8:10]),abs(r[y$hyp!="HJ",8:10]))<1e-10)
  v <- (f+r)/2
  colnames(v) <- as.character(2014:2023)
  top <- apply(v,1,max)
  at <- apply(abs(v-top)<=1e-10,1,function(x) paste(names(x)[x],collapse="+"))
  data.frame(y[c(.v1_time_ids,"season","cell","response")],
          early=rowSums(v[,1:5])/total,largest=top/total,peak=at,
          max_change=apply(abs(f-r),1,max),early_change=abs(rowSums(f[,1:5]-r[,1:5]))/total)
}

v1_time_comparison <- function(detail) {
  # For the archived grid, both maxima are unique. If a future grid
  # includes ties, stop here and report all competing annual sequences.
  w <- detail[detail$season=="warm",]
  cool <- detail[detail$season=="cool",]
  stopifnot(!anyDuplicated(v1_time_id(w)),identical(v1_time_id(w),v1_time_id(cool)))
  gap <- w$response-cool$response
  direction <- ifelse(abs(gap)<1e-10,"tie",ifelse(gap>0,"warm","cool"))
  data.frame(w[.v1_time_ids],warm=w$response,cool=cool$response,warm_cell=w$cell,cool_cell=cool$cell,
    gap=gap,leader=ifelse(direction=="tie",paste(w$cell,cool$cell,sep="+"),
                         ifelse(direction=="warm",w$cell,cool$cell)),
    height=pmax(w$response,cool$response),season=direction,
    warm_early=w$early,cool_early=cool$early,warm_largest=w$largest,cool_largest=cool$largest,
    max_year_change=pmax(w$max_change,cool$max_change),
    max_early_change=pmax(w$early_change,cool$early_change),row.names=NULL)
}

v1_time_doses <- function(fields,ctx) {
  warm <- rep(1:12 %in% c(1:4,11,12),10L)
  key <- expand.grid(panel=names(fields),weight=c(.35,.5,.65),zone=.v1_hj_zones,
                     season=c("warm","cool"),stringsAsFactors=FALSE)
  # Contrast the monthly blended doses and the finite log-survival
  # shifts in the original HJ curve, without demographic weighting.
  rows <- lapply(seq_len(nrow(key)),function(i) {
    z <- key[i,]
    a <- fields[[z$panel]]$measured
    j <- match(z$zone,.v1_hj_zones)
    q <- (z$weight*a[,j]+(1-z$weight)*a[,j+3L])[warm==(z$season=="warm")]
    stopifnot(length(q)==60L)
    m <- seq(10,52,3)
    slope <- ctx$bundle$params$do_adult_logistic_slope
    f <- function(d) log(.15+.85*plogis(slope*outer(q+d,m,"-")))/12
    g <- (f(2)-f(-2))/2
    data.frame(z,midpoint=m,p10=unname(quantile(q,.1)),median=median(q),
               p90=unname(quantile(q,.9)),n_below=colSums(outer(q,m,"<")),
               mean_log_survival_change=colMeans(g),row.names=NULL)
  })
  do.call(rbind,rows)
}
