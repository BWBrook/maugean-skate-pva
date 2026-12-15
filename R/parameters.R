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

# Apply explicit scalar/vector overrides cleanly onto a parameter list.
resolve_param_list <- function(bundle, overrides = list(), explicit = list()) {
  p <- bundle$params
  if (length(explicit)) {
    for (nm in names(explicit)) {
      if (!is.null(explicit[[nm]])) p[[nm]] <- explicit[[nm]]
    }
  }
  if (length(overrides)) {
    for (nm in names(overrides)) {
      if (!is.null(overrides[[nm]])) p[[nm]] <- overrides[[nm]]
    }
  }
  p
}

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
    params = NULL,
    max_age = NULL,
    longevity_mode = c("cap_only", "m_cy_updated"),
    archetype = c("none", "reference", "A", "B", "C", "astra_E45"),
    match_productivity = NULL,
    juv_alloc = c("reference", "proportional_0_3", "age0_neonate"),
    b = NULL,
    E = NULL,
    H = NULL,
    female_prob = NULL,
    maturity_col = c("p_mature", "p_mature_vbgf")) {
  longevity_mode <- match.arg(longevity_mode)
  archetype <- match.arg(archetype)
  juv_alloc <- match.arg(juv_alloc)
  maturity_col <- match.arg(maturity_col)

  if (is.null(match_productivity)) {
    match_productivity <- archetype %in% c("A", "B", "C", "astra_E45")
  }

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
    none = list(E = e_ref, H = h_ref, J = j_ref),
    reference = list(E = e_ref, H = h_ref, J = j_ref),
    A = list(E = e_ref, H = h_ref, J = j_ref),
    B = list(E = 90.0, H = eh_ref / 90.0, J = j_ref),
    C = list(E = 60.0, H = 0.45, J = ehj_ref / (60.0 * 0.45)),
    astra_E45 = list(E = 45.0, H = 0.55, J = ehj_ref / (45.0 * 0.55))
  )

  # Strict resolution order: explicit arg > params list > archetype/CSV default
  max_age_use <- as.integer(
    if (!is.null(max_age)) max_age else if (!is.null(params$max_age)) params$max_age else 13L
  )
  if (max_age_use < 7L) stop("max_age must be >= 7", call. = FALSE)

  b_use <- as.numeric(
    if (!is.null(b)) b else if (!is.null(params$breeding_prob_baseline)) params$breeding_prob_baseline else 0.85
  )
  e_use <- as.numeric(
    if (!is.null(E)) E
    else if (archetype != "none") arch_defaults$E
    else if (!is.null(params$wild_eggs_per_mature_female)) params$wild_eggs_per_mature_female
    else e_ref
  )
  h_use <- as.numeric(
    if (!is.null(H)) H
    else if (archetype != "none") arch_defaults$H
    else if (!is.null(params$egg_hatch_surv_benign)) params$egg_hatch_surv_benign
    else h_ref
  )
  fp_use <- as.numeric(
    if (!is.null(female_prob)) female_prob else if (!is.null(params$offspring_female_prob)) params$offspring_female_prob else 0.50
  )

  # CRITICAL V0.1 fix: NEVER compensate J unless match_productivity = TRUE!
  j_target <- if (isTRUE(match_productivity)) {
    if (is.null(E) && is.null(H) && archetype != "none") arch_defaults$J else ehj_ref / (e_use * h_use)
  } else {
    j_ref
  }

  if (abs(j_target - j_ref) > 1e-12 && juv_alloc == "reference") {
    juv_alloc <- "proportional_0_3"
  }

  chen_yuan <- function(a_max) exp(1.46 - 1.01 * log(a_max))
  delta_m <- if (longevity_mode == "m_cy_updated") {
    (1 / 3) * (chen_yuan(max_age_use) - chen_yuan(13))
  } else {
    0
  }

  n_ages <- max_age_use + 1L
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

    if (abs(j_target - j_ref) > 1e-12 && isTRUE(match_productivity)) {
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
    daughters <- if (is_female) fp_use * b_use * mat_ext * e_use * h_use else rep(0, n_ages)

    data.frame(
      age_min = seq.int(0L, max_age_use),
      age_max = c(seq.int(0L, max_age_use - 1L), Inf),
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
  c_coord <- fp_use * b_use * e_use * h_use * j_realized
  l4_exact <- sum(
    c(1, cumprod(f_out$p_surv[5:max_age_use])) * f_out$p_mature[5:n_ages]
  )

  list(
    rates = rates_df,
    female = f_out,
    male = m_out,
    params = list(
      max_age = max_age_use,
      longevity_mode = longevity_mode,
      archetype = archetype,
      match_productivity = isTRUE(match_productivity),
      juv_alloc = juv_alloc,
      b = b_use,
      E = e_use,
      H = h_use,
      J = j_realized,
      C = c_coord,
      L4 = l4_exact,
      female_prob = fp_use,
      maturity_col = maturity_col
    )
  )
}

# Re-resolve or preserve a caller-supplied schedule against effective parameter list `p`,
# never dropping maturity_col, longevity_mode, or matched-productivity J unintentionally.
.sync_schedule_with_params <- function(bundle, schedule = NULL, p, overrides = list()) {
  if (is.null(schedule)) {
    return(build_life_schedule(bundle$rates_table, params = p, match_productivity = FALSE))
  }
  # Only max_age alters the age-indexed rate table rows; b/E/H/female_prob flow through model$params
  needs_rebuild <- (as.integer(p$max_age) != as.integer(schedule$params$max_age))
  if (!needs_rebuild) {
    return(schedule)
  }
  sched_new <- build_life_schedule(
    bundle$rates_table,
    params = p,
    max_age = as.integer(p$max_age),
    longevity_mode = schedule$params$longevity_mode %||% "cap_only",
    archetype = "none",
    match_productivity = FALSE,
    juv_alloc = schedule$params$juv_alloc %||% "reference",
    b = as.numeric(p$breeding_prob_baseline),
    E = as.numeric(p$wild_eggs_per_mature_female),
    H = as.numeric(p$egg_hatch_surv_benign),
    female_prob = as.numeric(p$offspring_female_prob),
    maturity_col = schedule$params$maturity_col %||% "p_mature"
  )
  if (isTRUE(schedule$params$match_productivity)) {
    len_j <- min(4L, nrow(sched_new$female), nrow(schedule$female))
    sched_new$female$p_surv[seq_len(len_j)] <- schedule$female$p_surv[seq_len(len_j)]
    sched_new$male$p_surv[seq_len(len_j)] <- schedule$male$p_surv[seq_len(len_j)]
    sched_new$rates <- rbind(sched_new$female, sched_new$male)
    rownames(sched_new$rates) <- NULL
    sched_new$params$J <- prod(sched_new$female$p_surv[1:4])
    sched_new$params$match_productivity <- TRUE
  }
  sched_new
}

# Build exact monthly OpenPVA rate table + life_table_metrics vectors for both
# tau = 0 (no separate egg class) and tau > 0 (egg classes 0..(tau-1), free-swimming tau..).
build_monthly_life_table <- function(
    schedule,
    incubation_months = 7L,
    H_override = NULL,
    b_override = NULL,
    E_override = NULL,
    female_prob_override = NULL) {
  tau <- as.integer(incubation_months)
  f_tab <- schedule$female
  m_tab <- schedule$male
  max_age <- as.integer(schedule$params$max_age)
  b_use <- if (!is.null(b_override)) as.numeric(b_override) else schedule$params$b
  e_use <- if (!is.null(E_override)) as.numeric(E_override) else schedule$params$E
  h_use <- if (!is.null(H_override)) as.numeric(H_override) else schedule$params$H
  fp_use <- if (!is.null(female_prob_override)) as.numeric(female_prob_override) else schedule$params$female_prob

  n_fs <- 12L * max_age + 1L # free-swimming ages 0..(12*max_age) relative to hatch
  n_tot <- tau + n_fs

  make_sex_rows <- function(sex_df, is_female) {
    age_idx <- seq.int(0L, n_tot - 1L)
    fs_age_mo <- age_idx - tau
    is_egg <- fs_age_mo < 0L
    fs_year <- pmin(max_age, pmax(0L, fs_age_mo %/% 12L))
    p_surv_m <- numeric(n_tot)
    if (tau > 0L) {
      p_surv_m[is_egg] <- h_use^(1 / tau)
    }
    p_surv_m[!is_egg] <- sex_df$p_surv[fs_year[!is_egg] + 1L]^(1 / 12)
    p_surv_m[n_tot] <- 0

    # Maturation hazard applies strictly on birthday months (fs_age_mo > 0 & %% 12 == 0)
    is_bday <- (!is_egg) & (fs_age_mo > 0L) & ((fs_age_mo %% 12L) == 0L)
    p_mat_haz_m <- numeric(n_tot)
    p_mat_haz_m[is_bday] <- sex_df$p_mature_hazard[fs_year[is_bday] + 1L]

    # Monthly fecundity in daughters per female:
    # For tau > 0, egg survival H is realized across classes 0..(tau-1) so raw daughters = fp * b * p_mature * E
    # For tau == 0, hatched daughters = fp * b * p_mature * E * H
    daughters_m <- numeric(n_tot)
    if (is_female) {
      mult <- if (tau > 0L) fp_use * b_use * e_use else fp_use * b_use * e_use * h_use
      daughters_m[is_bday] <- sex_df$p_mature[fs_year[is_bday] + 1L] * mult
    }

    # Smooth monthly TL interpolation via VBGF fraction of year
    frac_age <- pmax(0, fs_age_mo / 12)
    a_lo <- pmin(max_age, floor(frac_age))
    a_hi <- pmin(max_age, a_lo + 1)
    w <- frac_age - a_lo
    tl_m <- ifelse(
      is_egg,
      0,
      (1 - w) * sex_df$tl_mm_vbgf[a_lo + 1L] + w * sex_df$tl_mm_vbgf[a_hi + 1L]
    )

    df <- data.frame(
      age_min = age_idx,
      age_max = c(seq.int(0L, n_tot - 2L), Inf),
      sex = rep(sex_df$sex[[1L]], n_tot),
      is_egg = as.integer(is_egg),
      p_surv_month = p_surv_m,
      p_mature_hazard_month = p_mat_haz_m,
      tl_mm_month = round(tl_m, 4),
      daughters_per_female_month = daughters_m,
      stringsAsFactors = FALSE
    )
    list(table = df, survival = p_surv_m, fecundity = daughters_m)
  }

  f_res <- make_sex_rows(f_tab, TRUE)
  m_res <- make_sex_rows(m_tab, FALSE)
  rates_df <- rbind(f_res$table, m_res$table)
  rownames(rates_df) <- NULL

  lt <- OpenPVA::life_table_metrics(
    survival = f_res$survival,
    fecundity = f_res$fecundity,
    timing = "post_breeding",
    plus_group = FALSE
  )

  list(
    rates = rates_df,
    survival_f = f_res$survival,
    fecundity_f = f_res$fecundity,
    lambda_month = lt$lambda,
    lambda_annualized = lt$lambda^12,
    r_annualized = log(lt$lambda) * 12,
    R0 = lt$R0,
    tau = tau,
    n_tot = n_tot,
    life_table = lt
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
  if (n == 0L) return(character(0))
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

.assign_binary_shares <- function(n, prob_first, labels = c(">15m", "0-15m")) {
  .assign_spatial_shares(n, stats::setNames(c(prob_first, 1 - prob_first), labels))
}

.assign_stratified_binary <- function(counts, prob_first, labels = c(">15m", "0-15m")) {
  unlist(lapply(counts, function(k) .assign_binary_shares(as.integer(k), prob_first, labels)))
}

.assign_stratified_spatial <- function(counts, shares) {
  unlist(lapply(counts, function(k) .assign_spatial_shares(as.integer(k), shares)))
}

# Decoupled 2D stratified assignment: assigns patch_id within each cell, then
# assigns depth_stratum independently within EVERY (cell, patch) subgroup to
# eliminate quasi-periodic aliasing between spatial and depth apportionments.
.assign_stratified_patch_depth <- function(counts, shares, prob_first, labels = c(">15m", "0-15m")) {
  patches <- character(0)
  depths <- character(0)
  patch_names <- names(shares)
  for (k in counts) {
    k_int <- as.integer(k)
    if (k_int <= 0L) next
    p_vec <- .assign_spatial_shares(k_int, shares)
    d_vec <- character(k_int)
    for (pnm in patch_names) {
      idx <- which(p_vec == pnm)
      if (length(idx) > 0L) {
        d_vec[idx] <- .assign_binary_shares(length(idx), prob_first, labels = labels)
      }
    }
    patches <- c(patches, p_vec)
    depths <- c(depths, d_vec)
  }
  list(patch_id = patches, depth_stratum = depths)
}

# Continuous piecewise-linear monthly VBGF total length (mm) matching build_monthly_life_table()
.compute_monthly_tl_vec <- function(sex_vec, fs_age_months, schedule) {
  f_tl <- schedule$female$tl_mm_vbgf
  m_tl <- schedule$male$tl_mm_vbgf
  max_age <- as.integer(schedule$params$max_age)
  frac_age <- pmax(0, as.numeric(fs_age_months) / 12.0)
  a_lo <- pmin(max_age, floor(frac_age))
  a_hi <- pmin(max_age, a_lo + 1L)
  w <- frac_age - a_lo
  is_f <- sex_vec == "F"
  tl_f <- (1 - w) * f_tl[a_lo + 1L] + w * f_tl[a_hi + 1L]
  tl_m <- (1 - w) * m_tl[a_lo + 1L] + w * m_tl[a_hi + 1L]
  round(ifelse(is_f, tl_f, tl_m), 4)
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
    female_prob = NULL,
    use_stable_age = TRUE,
    age_months_offset = 0L) {
  n0 <- as.integer(n0)
  if (is.null(female_prob)) female_prob <- schedule$params$female_prob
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
    female_prob = NULL,
    deep_share = 0.50,
    include_eggs_in_population = FALSE) {
  n0 <- as.integer(n0)
  if (is.null(female_prob)) female_prob <- schedule$params$female_prob
  mlt <- build_monthly_life_table(schedule, incubation_months = incubation_months)
  tau <- mlt$tau
  vec <- mlt$life_table$stable_age
  n_tot <- mlt$n_tot
  fs_idx <- seq.int(tau + 1L, n_tot)
  v_fs <- vec[fs_idx]
  scale_n <- n0 / sum(v_fs)

  n_f <- as.integer(round(n0 * female_prob))
  n_m <- n0 - n_f
  f_cnt <- .apportion_counts(n_f, v_fs)
  m_cnt <- .apportion_counts(n_m, v_fs)
  am_vec <- as.integer(c(rep(seq.int(0L, length(fs_idx) - 1L), f_cnt),
                         rep(seq.int(0L, length(fs_idx) - 1L), m_cnt)))
  sex_fs <- c(rep("F", n_f), rep("M", n_m))
  tl_fs <- .compute_monthly_tl_vec(sex_fs, am_vec, schedule)
  age_years <- am_vec %/% 12L
  mature_vec <- as.logical(c(
    .stratified_maturation(f_cnt, seq.int(0L, length(fs_idx) - 1L) %/% 12L, schedule$female$p_mature),
    .stratified_maturation(m_cnt, seq.int(0L, length(fs_idx) - 1L) %/% 12L, schedule$male$p_mature)
  ))

  if (isTRUE(include_eggs_in_population)) {
    # Native OpenPVA egg stage: append egg counts across classes 0..(tau-1)
    if (tau > 0L) {
      egg_cnt <- as.integer(round(vec[seq_len(tau)] * scale_n))
      n_e <- sum(egg_cnt)
      if (n_e > 0L) {
        n_ef <- as.integer(round(n_e * female_prob))
        n_em <- n_e - n_ef
        ef_cnt <- .apportion_counts(n_ef, vec[seq_len(tau)])
        em_cnt <- .apportion_counts(n_em, vec[seq_len(tau)])
        e_ages <- as.integer(c(rep(seq.int(0L, tau - 1L), ef_cnt),
                               rep(seq.int(0L, tau - 1L), em_cnt)))
        e_sex <- c(rep("F", n_ef), rep("M", n_em))
        # Decoupled 2D stratified assignment across every (sex, age, patch) cell
        cell_counts <- c(ef_cnt, em_cnt)
        pd_e <- .assign_stratified_patch_depth(cell_counts, shares, deep_share, labels = c(">15m", "0-15m"))
        all_age <- c(e_ages, as.integer(am_vec + tau))
        all_sex <- c(e_sex, sex_fs)
        all_stage <- c(rep("egg", n_e), rep("free_swimming", n0))
        all_depth <- c(pd_e$depth_stratum, rep("free_swimming", n0))
        all_mature <- c(rep(FALSE, n_e), mature_vec)
        all_patch <- c(pd_e$patch_id, .assign_spatial_shares(n0, shares))
        pop_native <- OpenPVA::pva_population(
          sex = all_sex,
          age = all_age,
          stage = all_stage,
          depth_stratum = all_depth,
          patch_id = all_patch,
          mature = all_mature,
          released_new = rep(FALSE, n_e + n0),
          wildborn = rep(TRUE, n_e + n0)
        )
        return(list(population = pop_native, capsules = NULL))
      }
    }
    pop_native <- OpenPVA::pva_population(
      sex = sex_fs,
      age = as.integer(am_vec + tau),
      stage = rep("free_swimming", n0),
      depth_stratum = rep("free_swimming", n0),
      patch_id = .assign_spatial_shares(n0, shares),
      mature = mature_vec,
      released_new = rep(FALSE, n0),
      wildborn = rep(TRUE, n0)
    )
    return(list(population = pop_native, capsules = NULL))
  }

  pop <- OpenPVA::pva_population(
    sex = sex_fs,
    age = as.integer(age_years),
    age_months = am_vec,
    tl_mm = tl_fs,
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
    cap_cnt <- as.integer(round(vec[seq_len(tau)] * scale_n))
    n_c <- sum(cap_cnt)
    if (n_c > 0L) {
      c_el <- rep(seq.int(0L, tau - 1L), cap_cnt)
      pd_c <- .assign_stratified_patch_depth(cap_cnt, shares, deep_share, labels = c(">15m", "0-15m"))
      caps <- list(
        dam_id = rep(1L, n_c),
        patch_id = pd_c$patch_id,
        depth_stratum = pd_c$depth_stratum,
        elapsed_months = as.integer(c_el),
        lay_time = as.integer(-c_el)
      )
    }
  }

  list(population = pop, capsules = caps)
}
