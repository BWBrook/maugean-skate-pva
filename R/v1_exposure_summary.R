# Summaries of paired deterministic endpoint counts. The source matrices
# are given per 1,000 free swimmers at the beginning of the decade.
v1_exposure_effect <- function(x,baseline,unit="log") {
  stopifnot(unit %in% c("log","count"),length(baseline)==nrow(x),min(baseline,x)>0)
  z <- if (unit=="log") 10*log(x/baseline) else x-baseline
  z[abs(z)<1e-10] <- 0
  z
}

v1_exposure_layers <- function(y,keys,unit) {
  names <- sprintf("F%02d",0:63)
  u <- v1_exposure_effect(y[,names],y[,"F00"],unit)
  total <- u[,"F63"]
  out <- data.frame(keys,unit=unit,total=total)
  # A mask has bit j-1 set when the jth cell comes from the fixed panel.
  # Each predecessor subset receives its proportion of the 720 orders.
  a <- 0:63
  size <- rowSums(sapply(0:5,function(i) bitwAnd(a,2^i)>0))
  contributions <- matrix(0,nrow(y),6L)
  for (i in 1:6) {
    bit <- 2^(i-1L)
    pos <- which(bitwAnd(a,bit)==0L)
    w <- 1/(6*choose(5,size[pos]))
    stopifnot(length(pos)==32L,abs(sum(w)-1)<1e-12)
    change <- u[,pos+bit]-u[,pos]
    avg <- as.numeric(change%*%w)
    avg[abs(avg)<1e-10] <- 0
    nm <- .v1_cells[i]
    out[[paste0(nm,"_only")]] <- u[,bit+1]
    out[[nm]] <- contributions[,i] <- avg
    out[[paste0(nm,"_min")]] <- apply(change,1,min)
    out[[paste0(nm,"_max")]] <- apply(change,1,max)
  }
  stopifnot(max(abs(rowSums(contributions)-total))<1e-8)
  # Exact comparison with literal permutations for a representative row
  # of each mechanism, including the response midpoint in HJ.
  pick <- unique(c(which(!duplicated(keys$hyp)),which(keys$juv_half==25),
                   which(keys$egg_half==32.5)))
  perm <- function(x) {
    if (length(x)==1) return(matrix(x,1))
    do.call(rbind,lapply(x,function(k) cbind(k,perm(setdiff(x,k)))))
  }
  orders <- perm(1:6)
  stopifnot(nrow(orders)==720L,!anyDuplicated(orders))
  check <- matrix(0,length(pick),6)
  for (i in 1:720) {
    path <- 1+c(0,cumsum(2^(orders[i,]-1)))
    ch <- u[pick,path[-1]]-u[pick,path[-7]]
    check[,orders[i,]] <- check[,orders[i,]]+ch
  }
  stopifnot(max(abs(check/720-contributions[pick,]))<1e-8)
  out$mid_only <- u[,"F07"]
  out$deep_only <- u[,"F56"]
  out$WHA_only <- u[,"F36"]
  out$TH_only <- u[,"F09"]
  out$SB_only <- u[,"F18"]
  out$WHA_joint_excess <- out$WHA_only-out$WHA_mid_only-out$WHA_deep_only
  out
}

v1_exposure_aggregation <- function(y,keys,unit) {
  x <- v1_exposure_effect(y,y[,"F00"],unit)
  changes <- x[,c("pooled","station","paired","F63")]-x[,c("F00","pooled","station","paired")]
  colnames(changes) <- c("precision","station_weight","pairing","fixed_sites")
  stopifnot(max(abs(rowSums(changes)-x[,"F63"]))<1e-8)
  single <- v1_exposure_effect(y[,paste0("th",1:4)],y[,"F63"],unit)
  span <- apply(single,1,max)-apply(single,1,min)
  data.frame(keys,unit=unit,changes,broad=x[,"F63"],narrow=x[,"narrow"],
             single,th_span=span,th_max_abs=apply(abs(single),1,max),
             wha_only=x[,"F36"],th_exceeds_WHA=span>abs(x[,"F36"])+1e-10)
}

v1_exposure_grid <- function(y,keys,design) {
  # Positive and negative shifts share a calendar-specific symmetric
  # margin. Ties within numerical resolution are retained.
  meta <- design$meta
  effect <- v1_exposure_effect(y,y[,"F00"])
  neutral <- keys$hyp %in% c("H0","HA","HM","HQ")
  stopifnot(max(abs(effect[neutral,]))<1e-9)
  fraction <- function(num,den) ifelse(abs(den)>1e-10,num/den,NA_real_)
  lead <- function(m) {
    apply(m,1,function(x) {
      if (max(x)<=1e-10) return("none")
      paste(names(x)[abs(x-max(x))<=1e-10],collapse="+")
    })
  }
  blocks <- list()
  for (base in .v1_bases) for (step in c(2L,5L)) {
    ids <- meta[meta$background==base & meta$size==step,]
    baseline <- y[,switch(base,original="F00",fixed="F63",narrow="narrow")]
    get <- function(direction,unit="log") {
      z <- ids[ids$direction==direction,]
      stopifnot(nrow(z)==13L,z$label[13]=="all",identical(z$label[1:12],rep(.v1_cells,2)))
      x <- v1_exposure_effect(y[,z$code],baseline,unit)
      colnames(x) <- paste(z$label,z$season,sep="_")
      x
    }
    plus <- get(1)
    minus <- get(-1)
    pc <- get(1,"count")
    mc <- get(-1,"count")
    stopifnot(min(plus)>= -1e-10,max(minus)<=1e-10,
              min(pc)>= -1e-9,max(mc)<=1e-9)
    sym <- (plus-minus)/2
    best <- lead(sym[,1:12])
    best_plus <- lead(plus[,1:12])
    best_minus <- lead(-minus[,1:12])
    at <- cbind(seq_len(nrow(y)),max.col(sym[,1:12],ties.method="first"))
    stopifnot(all((best=="none")==neutral))
    rem <- function(x) x[,13]-rowSums(x[,1:12])
    norm <- function(x) fraction(abs(rem(x)),pmax(abs(x[,13]),abs(rowSums(x[,1:12]))))
    blocks[[paste(base,step)]] <- data.frame(keys,panel=base,size=step,
      reference=baseline,leader=best,plus_leader=best_plus,minus_leader=best_minus,
      symmetric=sym[at],plus=plus[at],minus=minus[at],plus_count=pc[at],minus_count=mc[at],
      asymmetry=fraction(abs(plus[at]+minus[at]),2*sym[at]),
      all_plus=plus[,13],all_minus=minus[,13],
      plus_residual=rem(plus),minus_residual=rem(minus),
      plus_relative=norm(plus),minus_relative=norm(minus),
      broad_change=effect[,"F63"],narrow_change=effect[,"narrow"],
      stringsAsFactors=FALSE,row.names=NULL)
  }
  out <- do.call(rbind,unname(blocks))
  stopifnot(all(out$symmetric>=0),!anyDuplicated(out[c("component","state","panel","size")]))
  out
}

v1_exposure_envelopes <- function(grid) {
  # Summarise each family without giving the number of support points
  # a probabilistic interpretation. Keep a separate row per background.
  tag <- paste(grid$hyp,grid$panel,grid$size,grid$replacement)
  out <- lapply(split(grid,tag),function(q) {
    cell <- function(x) paste(sort(unique(x)),collapse="|")
    nz <- q$symmetric>1e-10
    largest <- function(x) if (all(!is.finite(x))) NA_real_ else max(abs(x),na.rm=TRUE)
    data.frame(q[1,c("hyp","replacement","panel","size")],n=nrow(q),
       leaders=cell(q$leader),n_direction_changes=sum(q$plus_leader!=q$minus_leader),
       min_response=min(q$symmetric),max_response=max(q$symmetric),
       min_count=min((q$plus_count-q$minus_count)/2),max_count=max((q$plus_count-q$minus_count)/2),
       max_asymmetry=largest(q$asymmetry),
       max_nonadditive=largest(c(q$plus_residual,q$minus_residual)),
       max_relative=largest(c(q$plus_relative,q$minus_relative)),
       broad_larger=sum(nz & abs(q$broad_change)>q$symmetric),
       narrow_larger=sum(nz & abs(q$narrow_change)>q$symmetric))
  })
  z <- do.call(rbind,unname(out))
  rownames(z) <- NULL
  z
}

v1_exposure_support <- function(design) {
  f <- design$fields
  tag <- c("F00","pooled","station","paired","F63")
  pairs <- list(c(1,2),c(2,3),c(3,4),c(4,5),c(1,5))
  compare <- function(pair) {
    a <- f[[tag[pair[1]]]]
    b <- f[[tag[pair[2]]]]
    d <- b-a
    data.frame(from=tag[pair[1]],to=tag[pair[2]],cell=.v1_cells,
               changed=colSums(matrix(abs(d)>1e-9,ncol=6)),
               initial=colMeans(matrix(a,ncol=6)),final=colMeans(matrix(b,ncol=6)),
               mean_difference=colMeans(matrix(d,ncol=6)),
               mean_abs=colMeans(matrix(abs(d),ncol=6)),max_abs=apply(matrix(abs(d),ncol=6),2,max))
  }
  support <- do.call(rbind,lapply(pairs,compare))
  rownames(support) <- NULL
  full <- f$F63-f$F00
  a <- vapply(f[paste0("th",1:4)],function(x) c(x[,1,]),numeric(240L))
  spread <- matrix(apply(a,1,function(x) diff(range(x))),120L,2L)
  wha <- abs(full[,3,])
  contrast <- data.frame(depth=dimnames(full)[[3]],n=nrow(spread),
    median_span=apply(spread,2,median),mean_span=colMeans(spread),
    wha_mean_abs=colMeans(wha),n_greater=colSums(spread>wha+1e-10),
    n_equal=colSums(abs(spread-wha)<1e-10),row.names=NULL)
  list(steps=support,spreads=contrast)
}

# Compare best zone in each season for the two-layer HJ control.
# The denominators are within-panel and within-weight. "gap" is warm
# minus cool, preserving the larger magnitude for negative perturbations.
v1_hj_seasons <- function(x) {
  p <- as.matrix(x[paste0("p_",.v1_hj_units)])
  m <- as.matrix(x[paste0("m_",.v1_hj_units)])
  n <- x$baseline
  stopifnot(all(p>n),all(m<n),min(m)>0)
  best <- function(g,tag) {
    one <- function(cols) {
      a <- g[,cols]
      value <- apply(a,1,max)
      named <- apply(abs(a-value)<1e-10,1,function(z) paste(.v1_hj_zones[z],collapse="+"))
      list(zone=named,top=value)
    }
    warm <- one(1:3)
    cool <- one(4:6)
    delta <- warm$top-cool$top
    key <- c("component","state","juv_half","replacement","panel","mid_weight")
    data.frame(x[key],response=tag,warm_zone=warm$zone,cool_zone=cool$zone,
       warm=warm$top,cool=cool$top,gap=delta,
       season=ifelse(abs(delta)<1e-10,"tie",ifelse(delta>0,"warm","cool")))
  }
  a <- best(5*log(p/m),"symmetric")
  rbind(a,best(10*log(p/n),"increase"),best(10*log(n/m),"decrease"))
}
