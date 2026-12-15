# Paired historical stress test defined in v1-oxygen/population-design.md.
# Source v1_setup.R, v1_handoff.R and v1_oxygen.R before use.
v1_oxygen_contexts <- function(ctx,panels) {
  f <- ctx$forcing
  take <- which(f$year %in% 2014:2023)
  at <- format(f$dates[take],"%Y-%m")
  a <- panels$original[at,,]
  b <- panels$month_layers[at,,]
  c20 <- panels$month_10m_20m[at,,]
  stopifnot(length(take)==120L,all(diff(take)==1L),all(a==f$do_pct[take,,2:3]),
            all(f$mhop_tpd[take]==0),identical(dimnames(a),dimnames(b)),
            identical(dimnames(a),dimnames(c20)),identical(dimnames(a)[[2]],names(ctx$pi)))
  weighted <- function(x) apply(x,c(1,3),function(u) sum(ctx$pi*u))
  shift <- weighted(b-a)
  level <- sweep(a,c(1,3),shift,"+")
  spatial <- sweep(b,c(1,3),shift,"-")
  stopifnot(max(abs(weighted(level)-weighted(b)),abs(weighted(spatial)-weighted(a)),
                abs(spatial+level-a-b))<1e-10)
  fields <- list(original=a,fixed=b,narrow=c20,level=level,spatial=spatial,
                 shared=v1_shared_contrast(a))
  contexts <- lapply(fields,function(x) {
    stopifnot(min(x)>=0,max(x)<=100)
    new <- f
    new$do_pct[take,,2:3] <- x
    stopifnot(identical(new$do_pct[-take,,],f$do_pct[-take,,]),
              identical(new$do_pct[,,1],f$do_pct[,,1]))
    .build_v1_static_context(ctx$bundle,new,effort=ctx$survey_eff)
  })
  stopifnot(identical(contexts$original,ctx))
  contexts
}

v1_oxygen_path_test <- function(key,contexts) {
  # Do not rescale on 2014 catches. Use the same pre-change population
  # as a within-row denominator for all endpoints.
  one <- function(x) {
    h <- v1_handoff_history(x,key)
    init <- v1_boundary_state(h,"2014-01-01")
    final <- v1_boundary_state(h,"2024-01-01")
    pop <- final$population
    ix <- seq.int(init$index+1L,final$index)
    stopifnot(length(ix)==120L)
    wha <- sum(pop$mass[pop$patch_id=="MH_WHA"])
    y <- c(free=final$free,mature=sum(pop$mass[pop$mature]),
           females=sum(pop$mass[pop$mature & pop$sex=="F"]),
           eggs=sum(final$eggs$mass),hatched=sum(h$p$history[ix,"hatched"]),wha=wha)
    keep <- seq_len(init$index*3L)
    list(start=init,earlier=h$p$visits[keep,,drop=FALSE],
         y=c(y*1000/init$free,wha_share=wha/final$free))
  }
  a <- lapply(contexts,one)
  stopifnot(all(vapply(a,function(z) identical(z$start,a$original$start) &&
             identical(z$earlier,a$original$earlier),logical(1))))
  y <- do.call(rbind,lapply(a,"[[","y"))
  stopifnot(all(is.finite(y)),min(y)>0,all(y[,"wha_share"]<=1),
            max(abs(y[,"wha"]/y[,"free"]-y[,"wha_share"]))<1e-12)
  z <- sweep(y,2,y["original",],"/")-1
  if (key$hyp %in% c("H0","HA","HQ")) stopifnot(max(abs(z))<1e-10)
  if (key$hyp=="HM") stopifnot(max(abs(z[,1:5]))<1e-10)
  data.frame(component=key$component,state=key$state,field=rownames(y),y,row.names=NULL)
}

# Symmetric attribution for a two-factor substitution. For abundance
# use log ratios. For spatial shares use ordinary probability differences.
v1_oxygen_parts <- function(a,b,level,spatial) {
  x <- ((level-a)+(b-spatial))/2
  y <- ((spatial-a)+(b-level))/2
  stopifnot(max(abs(x+y-(b-a)))<1e-10)
  list(level=x,spatial=y)
}

v1_oxygen_population_summary <- function(raw,keys) {
  id <- c("component","state")
  vars <- c("free","mature","females","eggs","hatched","wha","wha_share")
  rows <- split(raw,raw$field)
  stopifnot(!anyNA(raw),all(raw[vars]>0),!anyDuplicated(raw[c(id,"field")]),
    setequal(names(rows),c("original","fixed","narrow","level","spatial","shared")),
    all(vapply(rows,function(x) nrow(x)==nrow(keys) &&
                     all(x[id]==keys[id]),logical(1))),
    max(abs(raw$wha/raw$free-raw$wha_share))<1e-10)
  groups <- split(seq_len(nrow(keys)),paste(keys$hyp,keys$replacement))
  bind <- function(x,f) do.call(rbind,lapply(x,f))
  out <- bind(vars,function(v) {
    stable <- v=="wha_share"
    y <- lapply(rows,function(r) if (stable) r[[v]] else log(r[[v]]))
    d <- lapply(y,function(u) u-y$original)
    pieces <- v1_oxygen_parts(y$original,y$fixed,y$level,y$spatial)
    choices <- c(d[c("fixed","narrow","level","spatial","shared")],
                 list(level_part=pieces$level,spatial_part=pieces$spatial))
    bind(names(choices),function(kind) {
      part <- endsWith(kind,"_part")
      unit <- if (stable) "pp" else if (part) "100_log_ratio" else "pct"
      value <- choices[[kind]]*100
      if (!stable && !part) value <- expm1(choices[[kind]])*100
      value[abs(value)<1e-9] <- 0
      if (stable) {
        stopifnot(all(abs(value[keys$hyp %in% c("H0","HA","HQ")])==0))
      } else if (v!="wha") {
        stopifnot(all(abs(value[keys$hyp %in% c("H0","HA","HQ","HM")])==0))
      }
      bind(groups,function(ix) {
        z <- value[ix]
        data.frame(hyp=keys$hyp[ix[1]],replacement=keys$replacement[ix[1]],
           metric=v,contrast=kind,unit=unit,n=length(ix),
           min=min(z),max=max(z),max_abs=max(abs(z)))
      })
    })
  })
  rownames(out) <- NULL
  out
}
