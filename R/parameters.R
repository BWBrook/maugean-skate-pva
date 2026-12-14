# Parameter loading, dynamic vital-rate schedules, stationary dispersal,
# and competing-risks catastrophe helpers for the Maugean skate PVA.

load_skate_parameters <- function(
    param_path = "data/parameter-evidence.csv",
    rates_path = "data/vital-rates.csv") {
  param_table <- utils::read.csv(param_path, stringsAsFactors = FALSE)
  rates_table <- utils::read.csv(rates_path, stringsAsFactors = FALSE)

  params <- list()
  for (i in seq_len(nrow(param_table))) {
    nm <- param_table$parameter[[i]]
    tp <- param_table$type[[i]]
    val <- param_table$value[[i]]
    params[[nm]] <- switch(
      tp,
      integer = as.integer(round(as.numeric(val))),
      numeric = as.numeric(val),
      logical = as.logical(val),
      character = as.character(val),
      val
    )
  }

  numeric_cols <- c(
    "tl_mm_vbgf", "p_surv_benign", "p_surv_uncapped", "p_mature",
    "p_mature_hazard", "p_mature_vbgf", "eggs_per_female",
    "hatchlings_benign", "hatchlings_operational", "hatchlings_if_mature",
    "grant2023_p_surv", "grant2023_p_surv_uncapped"
  )
  for (col in numeric_cols) {
    OpenPVA::validate_age_sex_table(rates_table, value = col)
  }

  list(param_table = param_table, params = params, rates_table = rates_table)
}

# Extend VBGF length-at-age beyond max observed row via exact geometric increment.
.extend_vbgf_vector <- function(tl_vec, target_len) {
  n <- length(tl_vec)
  if (target_len <= n) return(tl_vec[seq_len(target_len)])
  ratio <- (tl_vec[n] - tl_vec[n - 1L]) / (tl_vec[n - 1L] - tl_vec[n - 2L])
  out <- numeric(target_len)
  out[seq_len(n)] <- tl_vec
  for (k in seq.int(n + 1L, target_len)) {
    out[k] <- out[k - 1L] + ratio * (out[k - 1L] - out[k - 2L])
  }
  out
}

.compute_maturation_hazard <- function(p_mature) {
  n <- length(p_mature)
  h <- numeric(n)
  prev <- 0
  for (i in seq_len(n)) {
    if (prev >= 1 - 1e-12) {
      h[i] <- 0
    } else if (p_mature[i] >= 1 - 1e-12) {
      h[i] <- 1
    } else {
      h[i] <- max(0, min(1, (p_mature[i] - prev) / (1 - prev)))
    }
    prev <- p_mature[i]
  }
  h
}

build_life_schedule <- function(
    rates_table,
    max_age = 13L,
    longevity_mode = c("cap_only", "m_cy_updated"),
    archetype = c("reference", "A", "B", "C", "astra_E45"),
    juv_alloc = c("reference", "proportional_0_3", "age0_neonate"),
    b = 0.85,
    E = NULL,
    H = NULL,
    female_prob = 0.50,
    maturity_col = c("p_mature", "p_mature_vbgf")) {
  longevity_mode <- match.arg(longevity_mode)
  archetype <- match.arg(archetype)
  juv_alloc <- match.arg(juv_alloc)
  maturity_col <- match.arg(maturity_col)
  max_age <- as.integer(max_age)
  if (max_age < 7L) stop("max_age must be >= 7", call. = FALSE)

  f_ref <- rates_table[rates_table$sex == "F", , drop = FALSE]
  f_ref <- f_ref[order(f_ref$age_min), , drop = FALSE]
  m_ref <- rates_table[rates_table$sex == "M", , drop = FALSE]
  m_ref <- m_ref[order(m_ref$age_min), , drop = FALSE]

  j_ref <- prod(f_ref$p_surv_benign[1:4])
  e_ref <- 24.0
  h_ref <- 0.55
  eh_ref <- e_ref * h_ref
  ehj_ref <- eh_ref * j_ref

  arch_defaults <- switch(
    archetype,
    reference = list(E = e_ref, H = h_ref, J = j_ref),
    A = list(E = e_ref, H = h_ref, J = j_ref),
    B = list(E = 90.0, H = eh_ref / 90.0, J = j_ref),
    C = list(E = 60.0, H = 0.45, J = ehj_ref / (60.0 * 0.45)),
    astra_E45 = list(E = 45.0, H = 0.55, J = ehj_ref / (45.0 * 0.55))
  )

  e_use <- if (is.null(E)) arch_defaults$E else as.numeric(E)
  h_use <- if (is.null(H)) arch_defaults$H else as.numeric(H)
  j_target <- if (is.null(E) && is.null(H)) {
    arch_defaults$J
  } else {
    ehj_ref / (e_use * h_use)
  }

  if (abs(j_target - j_ref) > 1e-12 && juv_alloc == "reference") {
    juv_alloc <- "proportional_0_3"
  }

  chen_yuan <- function(a_max) exp(1.46 - 1.01 * log(a_max))
  delta_m <- if (longevity_mode == "m_cy_updated") {
    (1 / 3) * (chen_yuan(max_age) - chen_yuan(13))
  } else {
    0
  }

  n_ages <- max_age + 1L
  build_sex <- function(sex_df, is_female) {
    m_base <- -log(sex_df$p_surv_uncapped)
    n_base <- nrow(sex_df)
    m_ext <- if (n_ages <= n_base) {
      m_base[seq_len(n_ages)]
    } else {
      c(m_base, rep(m_base[n_base], n_ages - n_base))
    }
    s_uncapped <- exp(-(m_ext + delta_m))
    s_surv <- s_uncapped
    s_surv[n_ages] <- 0

    if (abs(j_target - j_ref) > 1e-12) {
      if (juv_alloc == "proportional_0_3") {
        c_pow <- log(j_target) / log(j_ref)
        s_surv[1:4] <- s_surv[1:4]^c_pow
        s_uncapped[1:4] <- s_uncapped[1:4]^c_pow
      } else if (juv_alloc == "age0_neonate") {
        ratio <- j_target / j_ref
        s0_new <- s_surv[1L] * ratio
        if (s0_new <= 0 || s0_new > 1) {
          stop("age0_neonate allocation produced invalid S_0 = ", s0_new, call. = FALSE)
        }
        s_surv[1L] <- s0_new
        s_uncapped[1L] <- s0_new
      }
    }

    mat_raw <- sex_df[[maturity_col]]
    mat_ext <- if (n_ages <= n_base) {
      mat_raw[seq_len(n_ages)]
    } else {
      c(mat_raw, rep(mat_raw[n_base], n_ages - n_base))
    }
    mat_haz <- .compute_maturation_hazard(mat_ext)
    tl_ext <- .extend_vbgf_vector(sex_df$tl_mm_vbgf, n_ages)
    daughters <- if (is_female) female_prob * b * mat_ext * e_use * h_use else rep(0, n_ages)

    data.frame(
      age_min = seq.int(0L, max_age),
      age_max = c(seq.int(0L, max_age - 1L), Inf),
      sex = rep(sex_df$sex[[1L]], n_ages),
      tl_mm_vbgf = round(tl_ext, 4),
      p_surv = s_surv,
      p_surv_uncapped = s_uncapped,
      p_mature = mat_ext,
      p_mature_hazard = mat_haz,
      daughters_per_female = daughters,
      stringsAsFactors = FALSE
    )
  }

  f_out <- build_sex(f_ref, TRUE)
  m_out <- build_sex(m_ref, FALSE)
  rates_df <- rbind(f_out, m_out)
  rownames(rates_df) <- NULL

  j_realized <- prod(f_out$p_surv[1:4])
  c_coord <- female_prob * b * e_use * h_use * j_realized
  l4 <- sum(cumprod(f_out$p_surv[4:(max_age)]) / f_out$p_surv[4L] * f_out$p_mature[5:n_ages])
  # L4 defined as expected mature female-years lived from age 4 onward per age-4 female:
  l4_exact <- sum(
    c(1, cumprod(f_out$p_surv[5:max_age])) * f_out$p_mature[5:n_ages]
  )

  list(
    rates = rates_df,
    female = f_out,
    male = m_out,
    params = list(
      max_age = max_age,
      longevity_mode = longevity_mode,
      archetype = archetype,
      juv_alloc = juv_alloc,
      b = b,
      E = e_use,
      H = h_use,
      J = j_realized,
      C = c_coord,
      L4 = l4_exact,
      female_prob = female_prob,
      maturity_col = maturity_col
    )
  )
}

build_gravity_dispersal <- function(
    shares = c(MH_TableHead = 0.55, MH_SwanBasin = 0.25, MH_WHA = 0.20),
    mean_departure = 0.10,
    dt = 1,
    include_bathurst = TRUE) {
  if (abs(sum(shares) - 1) > 1e-12 || any(shares <= 0)) {
    stop("MH shares must be strictly positive and sum to 1", call. = FALSE)
  }
  if (mean_departure < 0) stop("mean_departure must be non-negative", call. = FALSE)

  gamma_annual <- mean_departure / (1 - sum(shares^2))
  if (gamma_annual > 1) {
    stop("Requested mean_departure exceeds feasible detailed-balance maximum", call. = FALSE)
  }
  gamma_dt <- 1 - (1 - gamma_annual)^dt

  k <- length(shares)
  p_mh <- (1 - gamma_dt) * diag(k) + gamma_dt * matrix(rep(shares, each = k), nrow = k)
  dimnames(p_mh) <- list(names(shares), names(shares))

  if (!include_bathurst) return(p_mh)

  patches <- c(names(shares), "Bathurst")
  p_full <- matrix(0, nrow = k + 1L, ncol = k + 1L, dimnames = list(patches, patches))
  p_full[seq_len(k), seq_len(k)] <- p_mh
  p_full[k + 1L, k + 1L] <- 1
  p_full
}

competing_risks_catastrophe <- function(
    s_tot,
    s_base_annual = 0.695,
    exposure_days = 348) {
  s_base <- s_base_annual^(exposure_days / 365)
  p_excess <- 1 - (s_tot / s_base)
  pmax(0, pmin(1, p_excess))
}

stage_catastrophe_mortality <- function(p_adult_excess, k_stage) {
  1 - (1 - p_adult_excess)^k_stage
}

# Deterministic nearest-integer apportionment preserving exact total sum.
.apportion_counts <- function(total, weights) {
  if (total == 0L) return(integer(length(weights)))
  weights <- pmax(0, weights)
  weights <- weights / sum(weights)
  raw <- total * weights
  base <- floor(raw)
  rem <- as.integer(total - sum(base))
  if (rem > 0L) {
    ord <- order(raw - base, seq_along(weights), decreasing = TRUE)
    add_idx <- ord[seq_len(rem)]
    base[add_idx] <- base[add_idx] + 1L
  }
  as.integer(base)
}

.assign_spatial_shares <- function(n, shares) {
  patch_names <- names(shares)
  p_shares <- shares / sum(shares)
  grid_idx <- integer(n)
  assigned <- integer(length(shares))
  for (pos in seq_len(n)) {
    pick <- which.max(pos * p_shares - assigned)
    grid_idx[pos] <- pick
    assigned[pick] <- assigned[pick] + 1L
  }
  patch_names[grid_idx]
}

.stratified_maturation <- function(counts, age_for_class, p_mature) {
  unlist(lapply(seq_along(counts), function(i) {
    k <- counts[[i]]
    if (!k) return(logical(0))
    n_mat <- as.integer(round(k * p_mature[age_for_class[[i]] + 1L]))
    c(rep(TRUE, n_mat), rep(FALSE, k - n_mat))
  }))
}

build_initial_population <- function(
    n0 = 3177L,
    schedule,
    shares = c(MH_TableHead = 0.55, MH_SwanBasin = 0.25, MH_WHA = 0.20),
    female_prob = 0.50,
    use_stable_age = TRUE,
    age_months_offset = 0L) {
  n0 <- as.integer(n0)
  f_tab <- schedule$female
  m_tab <- schedule$male
  n_ages <- nrow(f_tab)
  ages <- f_tab$age_min

  if (use_stable_age) {
    lt <- OpenPVA::life_table_metrics(
      survival = f_tab$p_surv,
      fecundity = f_tab$daughters_per_female,
      timing = "post_breeding",
      plus_group = FALSE
    )
    age_w <- lt$stable_age
  } else {
    age_w <- c(1, cumprod(f_tab$p_surv[-n_ages]))
    age_w <- age_w / sum(age_w)
  }

  n_female_total <- as.integer(round(n0 * female_prob))
  n_male_total <- n0 - n_female_total
  f_counts <- .apportion_counts(n_female_total, age_w)
  m_counts <- .apportion_counts(n_male_total, age_w)

  sex_vec <- c(rep("F", n_female_total), rep("M", n_male_total))
  age_vec <- as.integer(c(rep(ages, f_counts), rep(ages, m_counts)))
  mature_vec <- as.logical(c(
    .stratified_maturation(f_counts, ages, f_tab$p_mature),
    .stratified_maturation(m_counts, ages, m_tab$p_mature)
  ))

  OpenPVA::pva_population(
    sex = sex_vec,
    age = age_vec,
    age_months = as.integer(age_vec * 12L + as.integer(age_months_offset)),
    patch_id = .assign_spatial_shares(n0, shares),
    mature = mature_vec,
    released_new = rep(FALSE, n0),
    wildborn = rep(TRUE, n0)
  )
}

build_seasonal_initial_state <- function(
    n0 = 3177L,
    schedule,
    incubation_months = 7L,
    shares = c(MH_TableHead = 0.55, MH_SwanBasin = 0.25, MH_WHA = 0.20),
    female_prob = 0.50,
    deep_share = 0.50) {
  n0 <- as.integer(n0)
  tau <- as.integer(incubation_months)
  f_tab <- schedule$female
  m_tab <- schedule$male
  s_f <- f_tab$p_surv
  m_f <- f_tab$daughters_per_female
  h_surv <- schedule$params$H

  n_fs <- 12L * as.integer(schedule$params$max_age) + 1L
  n_tot <- n_fs + tau
  proj <- matrix(0, nrow = n_tot, ncol = n_tot)
  for (am in seq.int(0L, n_fs - 2L)) {
    a <- am %/% 12L
    p_s <- s_f[a + 1L]^(1 / 12)
    proj[am + 2L, am + 1L] <- p_s
    if ((am + 1L) %% 12L == 0L) {
      k <- (am + 1L) %/% 12L
      if (tau == 0L) {
        proj[1L, am + 1L] <- proj[1L, am + 1L] + p_s * m_f[k + 1L]
      } else {
        proj[n_fs + 1L, am + 1L] <- proj[n_fs + 1L, am + 1L] + p_s * (m_f[k + 1L] / h_surv)
      }
    }
  }
  if (tau > 0L) {
    p_egg <- h_surv^(1 / tau)
    for (e in seq.int(0L, tau - 1L)) {
      if (e + 1L < tau) {
        proj[n_fs + e + 2L, n_fs + e + 1L] <- p_egg
      } else {
        proj[1L, n_fs + e + 1L] <- p_egg
      }
    }
  }

  ev <- eigen(proj)
  idx <- which.max(Re(ev$values))
  vec <- abs(Re(ev$vectors[, idx]))
  v_fs <- vec[seq_len(n_fs)]
  scale_n <- n0 / sum(v_fs)

  n_f <- as.integer(round(n0 * female_prob))
  n_m <- n0 - n_f
  f_cnt <- .apportion_counts(n_f, v_fs)
  m_cnt <- .apportion_counts(n_m, v_fs)
  am_vec <- as.integer(c(rep(seq.int(0L, n_fs - 1L), f_cnt), rep(seq.int(0L, n_fs - 1L), m_cnt)))
  age_classes <- seq.int(0L, n_fs - 1L) %/% 12L
  mature_vec <- as.logical(c(
    .stratified_maturation(f_cnt, age_classes, f_tab$p_mature),
    .stratified_maturation(m_cnt, age_classes, m_tab$p_mature)
  ))

  pop <- OpenPVA::pva_population(
    sex = c(rep("F", n_f), rep("M", n_m)),
    age = as.integer(am_vec %/% 12L),
    age_months = am_vec,
    patch_id = .assign_spatial_shares(n0, shares),
    mature = mature_vec,
    released_new = rep(FALSE, n0),
    wildborn = rep(TRUE, n0)
  )

  caps <- list(
    dam_id = integer(), patch_id = character(),
    depth_stratum = character(), elapsed_months = integer(), lay_time = integer()
  )
  if (tau > 0L) {
    cap_cnt <- as.integer(round(vec[seq.int(n_fs + 1L, n_tot)] * scale_n))
    n_c <- sum(cap_cnt)
    if (n_c > 0L) {
      c_el <- rep(seq.int(0L, tau - 1L), cap_cnt)
      depth_vec <- ifelse((seq_len(n_c) / n_c) <= deep_share, ">15m", "0-15m")
      caps <- list(
        dam_id = rep(1L, n_c),
        patch_id = .assign_spatial_shares(n_c, shares),
        depth_stratum = depth_vec,
        elapsed_months = as.integer(c_el),
        lay_time = as.integer(-c_el)
      )
    }
  }

  list(population = pop, capsules = caps)
}
