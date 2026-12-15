# Sensitivity of the original historical projector to assigned oxygen.
# Design in docs/evidence/v1-oxygen/exposure-design.md. No response data.
.v1_exposure_root <- "docs/evidence/v1-oxygen"
.v1_cells <- c("TH_mid","SB_mid","WHA_mid","TH_deep","SB_deep","WHA_deep")
.v1_bases <- c("original","fixed","narrow")

v1_exposure_rows <- function() {
  records <- read.csv("docs/evidence/ckmr-freeze/state-probabilities.csv")
  a <- subset(records,mapping=="all" & calendar=="central")
  stopifnot(nrow(a)==360L,!anyDuplicated(a[c("component","state")]))
  key <- do.call(rbind,lapply(seq_len(nrow(a)),function(i) v1_key_from_record(a[i,])))
  stopifnot(all(a[names(key)]==key | (is.na(a[names(key)]) & is.na(key))))
  data.frame(a[c("component","state")],key,row.names=NULL)
}

v1_exposure_fields <- function(ctx) {
  read <- function(file) read.csv(file.path(.v1_exposure_root,paste0(file,".csv")))
  p <- v1_profile_panels(ctx,read("matched-profiles"))
  s <- read("sampling-support")
  at <- which(ctx$forcing$year %in% 2014:2023)
  dates <- ctx$forcing$dates[at]
  months <- format(dates,"%Y-%m")
  a <- p$original[months,,]
  b <- p$month_layers[months,,]
  narrow <- p$month_10m_20m[months,,]
  stopifnot(dim(a)[1]==120L,all(diff(at)==1L),all(ctx$forcing$mhop_tpd[at]==0),
            all(a==ctx$forcing$do_pct[at,,2:3]),nrow(s)==1920L,!anyNA(s),
            !anyDuplicated(s[c("date","zone","panel")]),all(s$n_mid>=1L),all(s$n_deep>=1L))
  support <- lapply(split(s,s$panel),function(r) {
    single <- grepl("^th",r$panel[1])
    zones <- if (single) .V1_ZONES[1] else .V1_ZONES
    r <- r[order(r$date,match(r$zone,zones)),]
    stopifnot(identical(r$zone,rep(zones,length(dates))),
              identical(as.Date(r$date),rep(dates,each=length(zones))))
    q <- b
    q[,zones,1] <- matrix(r$mid_pct,ncol=length(zones),byrow=TRUE)
    q[,zones,2] <- matrix(r$deep_pct,ncol=length(zones),byrow=TRUE)
    q
  })
  stopifnot(identical(support$fixed,b),max(abs(support$pooled-a))<.000501,
            all(round(support$pooled,3L)==a))
  # Check the labelled station columns independently of the Python medians.
  th <- vapply(support[paste0("th",1:4)],function(x) c(x[,1,]),numeric(240L))
  stopifnot(max(abs(apply(th,1,median)-c(b[,1,])))<1e-6)
  backgrounds <- list(original=a,fixed=b,narrow=narrow)
  fields <- list()
  metadata <- list()
  add <- function(code,value,group="substitution",panel="original",label=code,
                  bits="",season="",size=0L,direction=0L) {
    stopifnot(is.null(fields[[code]]),identical(dimnames(value),dimnames(a)),
              all(is.finite(value)),min(value)>=0,max(value)<=100)
    diff <- abs(value-backgrounds[[panel]])
    nz <- sum(diff>1e-12)
    if (direction!=0L) {
      stopifnot(nz==if (label=="all") 720L else 60L)
    }
    fields[[code]] <<- value
    metadata[[code]] <<- data.frame(code=code,group=group,background=panel,
      label=label,bits=bits,season=season,size=size,direction=direction,
      changed=nz,max_pp=max(diff),sum_pp=sum(diff))
  }
  # Binary digits in the order TH, SB, WHA at mid depth, then deep.
  for (i in 0:63) {
    bits <- as.integer(intToBits(i)[1:6])
    use <- array(rep(bits==1L,each=120L),dim(a))
    u <- a
    u[use] <- b[use]
    add(sprintf("F%02d",i),u,label="layers",bits=paste0("b",paste(bits,collapse="")))
  }
  stopifnot(identical(fields$F00,a),identical(fields$F63,b))
  add("narrow",narrow)
  for (key in c("pooled","station","paired",paste0("th",1:4)))
    add(key,support[[key]],panel=if (startsWith(key,"th")) "fixed" else "original")
  margin <- Reduce(pmin,lapply(backgrounds,function(x) pmin(x,100-x)))
  i <- which(margin<5,arr.ind=TRUE)
  stopifnot(nrow(i)==3L,all(i==rbind(c(25,2,1),c(6,3,2),c(106,3,2))),
            max(abs(margin[i]-c(4.40,3,4.05)))<1e-10)
  warm <- ctx$forcing$month[at] %in% c(11,12,1:4)
  for (panel in .v1_bases) for (size in c(2L,5L)) for (sign in c(-1L,1L)) {
    x <- backgrounds[[panel]]
    code <- paste0(substr(panel,1,1),size,if (sign==1L) "p" else "m")
    inc <- sign*pmin(margin,size)
    for (j in 1:13) {
      change <- inc
      if (j==13L) {
        label <- "all"
        season <- "both"
      } else {
        cell <- 1L+(j-1L)%%6L
        season <- if (j<=6L) "warm" else "cool"
        label <- .v1_cells[cell]
        mask <- outer(if (j<=6L) warm else !warm,1:6==cell,"&")
        change[!array(mask,dim(a))] <- 0
      }
      add(paste0(code,sprintf("%02d",j)),x+change,panel,panel,label,
          season=season,size=size,direction=sign)
    }
  }
  meta <- do.call(rbind,metadata)
  rownames(meta) <- NULL
  stopifnot(length(fields)==228L,identical(names(fields),meta$code))
  list(fields=fields,meta=meta,at=at)
}

v1_exposure_contexts <- function(ctx,design,take) {
  # Rebuild the two complete V1 contexts for each oxygen field, including
  # all derived spatial and visit variables. No monitoring outcomes.
  lapply(design$fields[take],function(a) {
    f <- ctx$forcing
    f$do_pct[design$at,,2:3] <- a
    u <- .build_v1_static_context(ctx$bundle,f,effort=ctx$survey_eff)
    list(u,v1_replacement(u))
  })
}

v1_exposure_endpoint <- function(ctx,k,at) {
  u <- ctx[[k$replacement+1L]]
  p <- v1_project(u,egg_half=k$egg_half,juv_half=k$juv_half,excess=k$excess,
                   move=k$move,pulse=k$pulse,window_end=k$window,trace=TRUE)
  y <- p$history
  init <- y[at[1L]-1L,]
  m <- y[at[length(at)],"mat"]
  stopifnot(is.finite(m),m>0,all(init>0))
  c(unname(1000*m/init["free"]),unname(init))
}

# Exploratory control (depth-design.md). Give both layers the same
# physical perturbation, then feed HJ the appropriate pair. Swapping
# the two layers is exactly equivalent to reversing the two weights.
.v1_hj_zones <- c("TH","SB","WHA")
.v1_hj_units <- c(paste0(.v1_hj_zones,"_warm"),paste0(.v1_hj_zones,"_cool"))

v1_hj_depth <- function(ctx,k,a,at,w) {
  stopifnot(k$hyp=="HJ",k$move==0,k$excess==0,k$pulse==1,is.na(k$egg_half),
            w %in% c(.35,.50,.65),nrow(a)==120L)
  warm <- ctx$forcing$month[at] %in% c(11,12,1:4)
  # Keep the spin-up dosage identical in every background and weight.
  evaluate <- function(j,d) {
    z <- a
    if (d!=0) {
      use <- if (j<=3L) warm else !warm
      area <- (j-1L)%%3L+1L
      z[use,area,] <- z[use,area,]+d
      stopifnot(min(z)>=0,max(z)<=100,sum(abs(z-a)>0)==120L)
    }
    avg <- w*z[,,1]+(1-w)*z[,,2]
    x <- ctx
    x$mid[at,] <- if (w==.50) avg else if (w==.35) z[,,2] else z[,,1]
    x$deep[at,] <- if (w==.50) avg else if (w==.35) z[,,1] else z[,,2]
    stopifnot(max(abs(.65*x$mid[at,]+.35*x$deep[at,]-avg))<1e-12)
    h <- v1_project(x,juv_half=k$juv_half,trace=TRUE)$history
    init <- h[at[1]-1L,]
    c(endpoint=unname(1000*h[tail(at,1),"mat"]/init["free"]),init)
  }
  mat <- cbind(evaluate(1,0),vapply(1:6,evaluate,numeric(7),d=2),
               vapply(1:6,evaluate,numeric(7),d=-2))
  stopifnot(max(abs(mat[-1,]-mat[-1,1]))==0)
  colnames(mat) <- c("baseline",paste0("p_",.v1_hj_units),paste0("m_",.v1_hj_units))
  list(y=mat[1,],init=mat[-1,1])
}
