# No CKMR observations are read here. The exact discrete mass table plus
# a lognormal scale integrates over all structural nodes without resampling
# error in the trend or survival distributions.
v1_atoms <- function(run) {
  x <- v1_bind(run$design,run$pieces,"target")
  ev <- subset(run$evidence,branch == "survey_only")
  stopifnot(identical(ev$component,run$design$component))
  design <- run$design
  survey <- v1_softmax(log(design$prior)+ev$log_ev)
  x$prior <- x$prior*design$prior[x$component]
  x$posterior <- x$posterior*design$post[x$component]
  x$survey <- x$survey*survey[x$component]
  chk <- aggregate(cbind(prior,posterior,survey) ~ mapping, x, sum)
  stopifnot(nrow(chk) == 2L, max(abs(as.matrix(chk[,-1])-1)) < 1e-8)
  x
}

v1_chao_scale <- function(ctx, z, split = FALSE) {
  p <- ctx$bundle$params$n0_2014_free_swimming
  scale <- v1_chao_sd(ctx)
  if (split) {
    spread <- abs(log(v1_limits(ctx,"n0_2014_free_swimming")/p))/qnorm(.975)
    scale <- ifelse(z < 0, spread[1], spread[2])
  }
  p * exp(scale*z)
}

# Mixture quantiles for the three abundance estimands. x gives abundance
# per unit of the shared, uncertain Chao scale. Split scales reproduce the
# two original asymmetric bounds exactly as a sensitivity.
v1_chao_quantile <- function(ctx, x, w, probs, split = FALSE) {
  stopifnot(all(x > 0), all(w >= 0), sum(w) > 0)
  w <- w/sum(w)
  p <- ctx$bundle$params$n0_2014_free_swimming
  sd <- log(v1_chao_scale(ctx,c(-1,1),split)/p)*c(-1,1)
  mu <- log(x*p)
  cdf <- function(z) sum(w*pnorm((z-mu)/ifelse(z >= mu,sd[2],sd[1])))
  vapply(probs,function(a) {
    interval <- c(min(mu)-9*max(sd),max(mu)+9*max(sd))
    exp(uniroot(function(z) cdf(z)-a,interval,tol=1e-10)$root)
  },numeric(1))
}

.v1_targets <- c("adult_arithmetic","adult_geometric","female_arithmetic",
                 "lambda_endpoint","lambda_ols","survival")
v1_freeze_summaries <- function(ctx, atoms, split = FALSE) {
  probs <- c(.05,.25,.5,.75,.95)
  by <- split(atoms,atoms$hyp)
  by$mixture <- atoms
  out <- lapply(names(by),function(h) {
    do.call(rbind,lapply(c("all","gear"),function(m) {
      a <- by[[h]][by[[h]]$mapping == m, ]
      do.call(rbind,lapply(c("prior","survey","posterior"),function(which) {
        w <- a[[which]]/sum(a[[which]])
        do.call(rbind,lapply(.v1_targets,function(key) {
          b <- a[[key]]
          is_n <- key %in% .v1_targets[1:3]
          qu <- if (is_n) v1_chao_quantile(ctx,b,w,probs,split) else v1_quantile(b,w,probs)
          data.frame(hyp = h,mapping = m,conditioning = which,target = key,
                     p05 = qu[1],p25 = qu[2],p50 = qu[3],p75 = qu[4],p95 = qu[5],
                     pr_decline = if (startsWith(key,"lambda")) sum(w[b < 1]) else NA_real_)
        }))
      }))
    }))
  })
  df <- do.call(rbind,out)
  rownames(df) <- NULL
  df
}

# Paired draws across anchor interpretations. The same calendar, parameter
# node and residual scale are used for both mappings. Save bulk draws in
# outputs, with exact state probabilities and the quantiles kept in Git.
v1_freeze_draws <- function(ctx, atoms, n = 32768L, seed = 732400L) {
  set.seed(seed)
  by <- split(atoms,atoms$hyp)
  by$mixture <- atoms
  lapply(by,function(g) {
    a <- g[g$mapping == "all", ]
    b <- g[g$mapping == "gear", ]
    stopifnot(identical(a$component,b$component),identical(a$state,b$state))
    out <- setNames(vector("list",3L),c("prior","survey","posterior"))
    for (key in names(out)) {
      i <- v1_pick(a[[key]],n)
      anchor <- v1_chao_scale(ctx,rnorm(n))
      x <- data.frame(component = a$component[i], state = a$state[i], chao = anchor)
      for (target in .v1_targets[1:3]) {
        x[[paste0(target,"_all")]] <- a[[target]][i]*anchor
        x[[paste0(target,"_gear")]] <- b[[target]][i]*anchor
      }
      out[[key]] <- cbind(x,a[i,.v1_targets[4:6]],row.names = NULL)
    }
    out
  })
}
