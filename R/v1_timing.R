# Annual attribution of finite oxygen perturbations, design e997121.
# V1 expected populations are linear in the numbers at each age and
# depth. Propagate numbers forward and terminal mature values backward
# with transposed monthly maps. This does not alter the forecast model.
.v1_time_root <- "docs/evidence/v1-oxygen/sensitivity"
.v1_time_clocks <- c("measured","flat","exchanged")
.v1_time_fields <- c(original="F00",fixed="F63",narrow="narrow")
.v1_egg_units <- c(paste0(.v1_cells,"_warm"),paste0(.v1_cells,"_cool"))

v1_time_fields <- function(ctx) {
  d <- v1_exposure_fields(ctx)
  year <- ctx$forcing$year[d$at]
  mo <- ctx$forcing$month[d$at]
  warm <- mo %in% c(11,12,1:4)
  other <- rep(0:9,each=12L)*12L+(mo+5L)%%12L+1L
  stopifnot(all(year==year[other]),all(warm!=warm[other]),all(other[other]==1:120),
            identical(as.integer(year),rep(2014:2023,each=12L)))
  out <- lapply(.v1_time_fields,function(code) {
    v <- matrix(d$fields[[code]],ncol=6L,dimnames=list(NULL,.v1_cells))
    annual <- rowsum(v,year)/12
    f <- list(measured=v,flat=annual[rep(1:10,each=12L),],exchanged=v[other,])
    stopifnot(identical(names(f),.v1_time_clocks))
    for (x in f) stopifnot(max(abs(rowsum(x,year)/12-annual))<1e-10,min(x)>=2,max(x)<=98)
    f
  })
  out
}

v1_time_settings <- function(key,ctx) {
  h <- key$hyp=="HJ"
  limits <- v1_limits(ctx,"egg_depth_deep_share")
  deep <- ctx$bundle$params$egg_depth_deep_share
  stopifnot(all(c(limits,deep)==c(.15,.85,.50)))
  expand.grid(panel=names(.v1_time_fields),
              weight=if (h) c(.65,.5,.35) else c(deep,limits),
              clock=if (h) .v1_time_clocks else "measured",
              stringsAsFactors=FALSE)
}

v1_time_state <- function(ctx,key) {
  stopifnot(key$hyp %in% c("HJ","HE","HX"),key$move==0,key$pulse==1)
  h <- v1_handoff_history(ctx,key)
  u <- h$ctx
  p <- u$bundle$params
  at <- which(u$forcing$year %in% 2014:2023)
  ic <- v1_boundary_state(h,"2014-01-01")
  n <- u$n
  tau <- u$tau
  f <- 2L*n
  total <- f+2L*tau
  female <- 1:n
  male <- n+female
  age <- u$age
  cap <- c(n,f)
  advance <- setdiff(1:f,cap)
  mid <- f+seq_len(tau)
  deep <- mid+tau
  eggs <- c(mid,deep)
  zero <- matrix(0,3L,total)
  # The historical state is identical even when the subsequent allocation
  # of newly laid eggs changes. Maturity is a fraction within sex and age.
  a <- matrix(ic$population$mass,3L)
  z <- cbind(a[,1:f]+a[,f+1:f],matrix(ic$eggs$mass,3L))*1000/ic$free
  m <- zero
  m[,1:f] <- rep(h$mature,each=3L)
  stopifnot(length(at)==120L,at[1]==ic$index+1L,ncol(z)==total,
            abs(sum(z[,1:f])-1000)<1e-10,tau==7L,
            min(age[female][h$mature[female]>0])==48L,
            min(age[male][h$mature[male]>0])==36L,
            abs(sum(z*m)-1000*sum(ic$population$mass[ic$population$mature])/ic$free)<1e-9)
  move <- u$p_disp
  stopifnot(max(abs(colSums(move)-1))<1e-12,all(u$surv[,cap]==0))
  path <- v1_handoff_path(h,at)
  adult <- vapply(path,"[[",numeric(1),"adult_mult")
  gill <- (1-u$forcing$gillnet_mort_annual[at])^(1/12)
  motile <- which(age[advance]<48L)
  older <- which(age[advance]>=48L)
  # Columns of each rate matrix match source, omitting terminal ages.
  rate <- array(0,c(3L,total-2L,120L))
  for (i in 1:120) {
    rate[,motile,i] <- u$surv[,advance[motile]]*gill[i]
    rate[,older,i] <- u$surv[,advance[older]]*adult[i]
  }
  rate[,eggs-2L,] <- p$egg_hatch_surv_benign^(1/tau)
  stopifnot(all(rate>=0),all(rate<=1))
  visits <- which(u$forcing$year==2023 & u$forcing$month==12)
  list(z=z,terminal=m,zero=zero,source=c(advance,eggs),target=advance+1L,cap=cap,
       free=seq_along(advance),move=move,back=t(move),motile=motile,
       new=c(1L,n+1L),sex=c(p$offspring_female_prob,1-p$offspring_female_prob),
       lay=u$birth,b=h$mature[u$birth]*p$wild_eggs_per_mature_female*p$breeding_prob_baseline,
       deposited=c(mid[1],deep[1]),hatching=c(tail(mid,1),tail(deep,1))-2L,
       previous=c(mid[-tau],deep[-tau])-2L,carried=c(mid[-1],deep[-1]),
       mid=mid-2L,deep=deep-2L,rate=rate,params=p,key=key,tau=tau,
       reference=1000*h$p$history[visits,"mat"]/ic$free,
       warm=u$forcing$month[at] %in% c(11,12,1:4))
}

v1_time_rates <- function(x,a,w,j=1L,delta=0) {
  # A scalar delta applies in the selected season. A vector permits
  # direct replays that switch sign in a specified year.
  juvenile <- x$key$hyp=="HJ"
  width <- if (juvenile) 3L else 6L
  use <- if (j<=width) x$warm else !x$warm
  cell <- (j-1L)%%width+1L
  stopifnot(j>=1,j<=2*width,length(delta) %in% c(1L,120L))
  p <- x$params
  if (juvenile) a <- w*a[,1:3]+(1-w)*a[,4:6]
  a[,cell] <- a[,cell]+use*delta
  s <- x$rate
  # Replicate each three-zone multiplier over age within its own month.
  fill <- function(q,cols) {
    array(t(q)[,rep(1:120,each=length(cols))],c(3L,length(cols),120L))
  }
  if (juvenile) {
    risk <- (.15+.85*plogis((a-x$key$juv_half)*p$do_adult_logistic_slope))^(1/12)
    s[,x$motile,] <- s[,x$motile,]*fill(risk,x$motile)
    w <- p$egg_depth_deep_share
  } else {
    floor <- p$egg_hatch_surv_hypoxic_floor
    risk <- (floor+(1-floor)*plogis((a-x$key$egg_half)*p$do_egg_logistic_slope))^(1/x$tau)
    s[,x$mid,] <- s[,x$mid,]*fill(risk[,1:3],x$mid)
    s[,x$deep,] <- s[,x$deep,]*fill(risk[,4:6],x$deep)
  }
  list(rate=s,share=c(1-w,w))
}

v1_time_forward <- function(x,op,annual=TRUE,months=120L) {
  stopifnot(length(months)==1L,months %in% 1:120,!annual || months==120L)
  z <- x$z
  record <- matrix(0,length(z),11L)
  record[,1] <- z
  for (i in seq_len(months)) {
    survived <- z[,x$source]*op$rate[,,i]
    z[,x$target] <- x$move%*%survived[,x$free]
    hatch <- rowSums(survived[,x$hatching])
    z[,x$new] <- tcrossprod(hatch,x$sex)
    z[,x$carried] <- survived[,x$previous]
    z[,x$deposited] <- tcrossprod(as.numeric(z[,x$lay]%*%x$b),op$share)
    if (annual && i%%12L==0L) record[,1L+i%/%12L] <- z
  }
  if (annual) record else z
}

v1_time_backward <- function(x,op) {
  # Each column gives the mature count at the last census attributable to
  # one animal or capsule of each type alive at an earlier boundary.
  y <- x$terminal
  record <- matrix(0,length(y),11L)
  record[,11] <- y
  g <- x$zero[,x$source]
  for (i in 120:1) {
    # A mature female has her own continuation and her daughters' and
    # sons' contribution through newly laid eggs at the end of this step.
    eggs <- as.numeric(y[,x$deposited]%*%op$share)
    y[,x$lay] <- y[,x$lay]+tcrossprod(eggs,x$b)
    g[,x$free] <- x$back%*%y[,x$target]
    g[,x$previous] <- y[,x$carried]
    hatch <- as.numeric(y[,x$new]%*%x$sex)
    g[,x$hatching] <- hatch
    y[,x$source] <- g*op$rate[,,i]
    # Terminal-age animals never advance or reproduce from this instant.
    y[,x$cap] <- 0
    if (i%%12L==1L) record[,1L+(i-1L)%/%12L] <- y
  }
  record
}

.v1_fyears <- paste0("f",2014:2023)
.v1_ryears <- paste0("r",2014:2023)
v1_time_pair <- function(x,a,w,j,replay=FALSE) {
  s1 <- v1_time_rates(x,a,w,j,2)
  s0 <- v1_time_rates(x,a,w,j,-2)
  f1 <- v1_time_forward(x,s1)
  f0 <- v1_time_forward(x,s0)
  b1 <- v1_time_backward(x,s1)
  b0 <- v1_time_backward(x,s0)
  plus <- colSums(f1*b1)
  minus <- colSums(f0*b0)
  err <- max(abs(plus-plus[11]),abs(minus-minus[11]))
  stopifnot(identical(f1[,1],f0[,1]),min(f1,f0,b1,b0)>=0,err<1e-9,
            min(minus)>0,plus[11]>=minus[11]-1e-10)
  # A plus prefix and minus suffix give the trajectory at each step
  # of the chronological substitution. Exchange them for reverse order.
  pm <- colSums(f1*b0)
  mp <- colSums(f0*b1)
  g <- 5*log(plus[11]/minus[11])
  forward <- 5*diff(log(pm))
  reverse <- -5*diff(log(mp))
  forward[abs(forward)<1e-10] <- 0
  reverse[abs(reverse)<1e-10] <- 0
  stopifnot(min(forward,reverse)>=0,abs(sum(forward)-g)<1e-9,
            abs(sum(reverse)-g)<1e-9)
  if (x$key$hyp!="HJ") {
    # Last hatch able to mature is December 2020 (males).
    stopifnot(all(forward[8:10]==0),all(reverse[8:10]==0))
  }
  if (replay) {
    for (last in c(1L,4L,7L,9L)) {
      d <- ifelse(1:120<=12*last,2,-2)
      m <- function(delta) sum(x$terminal*v1_time_forward(x,v1_time_rates(x,a,w,j,delta),FALSE))
      stopifnot(abs(m(d)-pm[last+1L])<1e-9,abs(m(-d)-mp[last+1L])<1e-9)
    }
  }
  names(forward) <- .v1_fyears
  names(reverse) <- .v1_ryears
  c(minus=minus[11],plus=plus[11],response=g,err=err,forward,reverse)
}

v1_time_reference <- function() {
  path <- function(n) file.path(.v1_time_root,paste0(n,".csv"))
  doses <- read.csv(path("depth-counts"))
  old <- read.csv(file.path(.v1_exposure_root,"population.csv"))
  rows <- lapply(names(.v1_time_fields),function(m) read.csv(path(m)))
  names(rows) <- names(.v1_time_fields)
  list(juvenile=doses,egg=rows,old=old)
}

v1_time_history <- function(ctx,key,fields,ref,quick=FALSE) {
  x <- v1_time_state(ctx,key)
  juvenile <- key$hyp=="HJ"
  units <- if (juvenile) .v1_hj_units else .v1_egg_units
  settings <- v1_time_settings(key,ctx)
  same <- function(r) r$component==key$component & r$state==key$state
  if (quick) settings <- settings[c(1,5,nrow(settings)),]
  paths <- lapply(seq_len(nrow(settings)),function(i) {
    s <- settings[i,]
    a <- fields[[s$panel]][[s$clock]]
    w <- s$weight
    table <- t(vapply(seq_along(units),function(j) v1_time_pair(x,a,w,j),numeric(24)))
    check <- NA_real_
    if (juvenile && s$clock=="measured") {
      p <- ref$juvenile
      d <- p[same(p) & p$panel==s$panel & p$mid_weight==w,]
      stopifnot(nrow(d)==1L)
      check <- max(abs(table[,"minus"]-as.numeric(d[paste0("m_",units)])),
                   abs(table[,"plus"]-as.numeric(d[paste0("p_",units)])))
    } else if (!juvenile && w==.5) {
      p <- ref$egg[[s$panel]]
      d <- p[same(p),]
      stopifnot(nrow(d)==1L)
      prefix <- paste0(substr(s$panel,1L,1L),"2")
      names_at <- function(sign) paste0(prefix,sign,sprintf("%02d",1:12))
      check <- max(abs(table[,"minus"]-as.numeric(d[names_at("m")])),
                   abs(table[,"plus"]-as.numeric(d[names_at("p")])))
    }
    if (is.finite(check)) stopifnot(check<1e-9)
    data.frame(key[c("component","state","hyp","replacement","window","egg_half","juv_half","excess")],
      s,cell=units,agreement=check,table,stringsAsFactors=FALSE,row.names=NULL)
  })
  orig <- ref$old
  target <- orig$mature[same(orig) & orig$field=="original"]
  stopifnot(length(target)==1L,abs(target-x$reference)<1e-9)
  expected <- if (juvenile) .65 else .50
  base <- v1_time_forward(x,v1_time_rates(x,fields$original$measured,expected),FALSE)
  stopifnot(abs(sum(x$terminal*base)-target)<1e-9)
  do.call(rbind,paths)
}
