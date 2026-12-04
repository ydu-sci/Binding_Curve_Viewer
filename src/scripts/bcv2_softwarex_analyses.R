# =============================================================================
# BCV 2.0 — analyses for the revision of SoftwareX manuscript 
#
# The simulation functions below reuse, unchanged, the helper functions of the
# four Shiny applications in src/shiny-apps/ (they are sourced from the app.R
# files; the UI and server parts are skipped). The Monte Carlo loops are the
# server loops of the applications with two additions that are OFF by default:
#   * starting values other than 0.5 x the true values ("start"),
#   * other error models: proportional readout noise and errors in the
#     concentrations ("noise", "conc_err").
# With the defaults, every run reproduces the application exactly (same seed,
# same random-number order, same fits).
#
# Usage (Colab R runtime or local R >= 4.3 with ggplot2 and minpack.lm),
# from the repository root:
#   Rscript src/scripts/bcv2_softwarex_analyses.R . <out_dir> [parts]
#   parts: comma-separated subset of
#          base,grid,start,noise,boot,valid,time,figs   (default: all)
# Example:
#   Rscript src/scripts/bcv2_softwarex_analyses.R . out base,valid
# Run time with all parts: about 30 min on one core (the 100,000-experiment
# bootstrap run takes about 9 min). Run under a UTF-8 locale (the default on
# Colab; elsewhere e.g. LC_ALL=C.UTF-8) so that en dashes in figure labels render.
#
# Outputs and where they are reported:
#   A_default_examples.csv            Sections 3.1-3.3 (Kd = 100, 10, 1 nM; kinetics; competition)
#   B_grid_kd/kin/comp.csv             Supplementary Tables S1-S3, Fig. 2c, Fig. 3c
#   C_start_values.csv                 Supplementary Table S4
#   D_error_models.csv                 Supplementary Table S5
#   E_bootstrap_stability.csv          Supplementary Table S6 (B = 200 and B = 1999)
#   F_validation_nikolovska_coleska.csv Supplementary Table S7, Fig. S1
#   G_time_*.csv                       Section 3.4, Fig. 5
#   Fig2-Fig5, FigS1 (.png, .pdf)      figures of the article and Fig. S1
# Estimates are summarised as geometric mean x/÷ geometric SD factor (gmean,
# gsd_factor) and as median with 2.5-97.5% range (median, q025, q975).
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(minpack.lm)
})

args  <- commandArgs(trailingOnly = TRUE)
REPO  <- if (length(args) >= 1) args[1] else "."
OUT   <- if (length(args) >= 2) args[2] else "bcv2_revision_out"
PARTS <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else
  c("base", "grid", "start", "noise", "boot", "valid", "time", "figs")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

KS_B_APP   <- 200L     # bootstrap replicates of the KS test, as in the modules
KS_B_CHECK <- 1999L    # larger B, used only to check the modules' choice (part boot)
N_EXP    <- 1000L      # simulated experiments per condition (server default)

# -----------------------------------------------------------------------------
# 0. Load the helper functions of an application (skip shiny UI/server)
# -----------------------------------------------------------------------------
load_app <- function(app) {
  path  <- file.path(REPO, "src", "shiny-apps", app, "app.R")
  env   <- new.env(parent = globalenv())
  exprs <- parse(path, keep.source = FALSE)
  for (e in exprs) {
    if (is.call(e)) {
      fn <- paste(deparse(e[[1]]), collapse = "")
      if (fn == "library" && as.character(e[[2]]) %in% c("shiny", "bslib")) next
      if (fn == "shinyApp") next
      if (fn %in% c("<-", "=") &&
          paste(deparse(e[[2]]), collapse = "") %in% c("ui", "server")) next
    }
    eval(e, env)
  }
  env
}
KD   <- load_app("kd-sim")
KIN  <- load_app("kin-sim")
COMP <- load_app("comp-sim")
TIME <- load_app("time-sim")

# -----------------------------------------------------------------------------
# 1. Summary statistics of a vector of estimates
#    lin: converged fits incl. those at the lower bound (as in the apps)
#    log: converged fits excl. the bound
# -----------------------------------------------------------------------------
skewness <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3) return(NA_real_)
  m <- mean(x); s <- sd(x); mean(((x - m) / s)^3)
}

summarise_est <- function(est, status, truth, label, B = KS_B_APP,
                          bound_label = "boundary", null_cache = NULL) {
  if (is.null(null_cache)) null_cache <- new.env(parent = emptyenv())
  n_all  <- length(est)
  lin    <- est[status %in% c("ok", bound_label)]
  lg     <- est[status == "ok"]
  q      <- if (length(lin)) quantile(lin, c(0.025, 0.5, 0.975), names = FALSE) else rep(NA, 3)
  l10    <- log10(lg)
  ks_lin <- KD$ks_boot_test(lin, null_cache, B = B)
  ks_log <- KD$ks_boot_test(l10, null_cache, B = B)
  data.frame(
    estimate   = label,
    truth      = truth,
    n          = n_all,
    pct_ok     = 100 * mean(status == "ok"),
    pct_bound  = 100 * mean(status == bound_label),
    pct_nonconv= 100 * mean(status == "nonconv"),
    pct_failed = 100 * mean(status == "failed"),
    median     = q[2], q025 = q[1], q975 = q[3],
    median_rel = q[2] / truth,
    width95_rel= (q[3] - q[1]) / truth,
    gmean      = if (length(lg)) 10^mean(l10) else NA,
    gsd_factor = if (length(lg) > 1) 10^sd(l10) else NA,
    amean      = if (length(lin)) mean(lin) else NA,
    sd         = if (length(lin) > 1) sd(lin) else NA,
    skew_lin   = skewness(lin), skew_log = skewness(l10),
    D_lin = ks_lin$D, p_lin = ks_lin$p, D_log = ks_log$D, p_log = ks_log$p,
    stringsAsFactors = FALSE)
}

# Data-derived starting values for a rising saturation curve: plateau = mean
# signal at the top concentration, Kd = concentration at which the mean signal
# first reaches half of that plateau (linear interpolation on log scale).
half_max_conc <- function(x, y) {
  m  <- tapply(y, x, mean); xs <- as.numeric(names(m)); m <- as.numeric(m)
  o  <- order(xs); xs <- xs[o]; m <- m[o]
  top <- max(m[length(m)], max(m)); h <- top / 2
  k <- which(m >= h)[1]
  if (is.na(k) || k == 1) return(list(x50 = xs[max(1, k, na.rm = TRUE)], top = top))
  f <- (h - m[k - 1]) / (m[k] - m[k - 1])
  list(x50 = 10^(log10(xs[k - 1]) + f * (log10(xs[k]) - log10(xs[k - 1]))), top = top)
}

# Error models -----------------------------------------------------------------
# readout noise: "additive"     SD = ratio * [P]total (application default)
#                "proportional" SD = cv * true signal
# conc_err:      list(p_cv = ..., x_cv = ...): lognormal multiplicative error with
#                the given CV on [P]total per experiment (systematic, e.g. active
#                fraction or stock error) and on each titrant concentration per
#                point (pipetting); the fit uses the nominal concentrations.
lnorm_mult <- function(n, cv) exp(rnorm(n, -0.5 * log(1 + cv^2), sqrt(log(1 + cv^2))))

# -----------------------------------------------------------------------------
# 2. Kd module (kd-sim) — server loop of the application
# -----------------------------------------------------------------------------
run_kd <- function(kd = 100, pt = 100, conc_pts = 9L, repN = 5L, ratio = 0.025,
                   expN = N_EXP, seed = 1L, mode = "default", top = NA, dil = NA,
                   start = 0.5, noise = "additive", cv = 0.05,
                   conc_err = NULL, B = KS_B_APP, return_raw = FALSE) {
  set.seed(seed)
  lt_nominal <- KD$build_lt_series(mode, kd, pt, conc_pts, top, dil)
  lt_array   <- rep(lt_nominal, each = repN)
  n_pts      <- length(lt_array)
  n_total    <- n_pts * expN
  pl_true    <- KD$formula1(lt_array, kd, pt)
  if (identical(noise, "additive")) {
    eps <- rnorm(n_total, sd = ratio * pt)
  } else {
    eps <- rnorm(n_total) * cv * rep(pl_true, expN)
  }
  pl_mean <- rep(pl_true, expN)
  if (!is.null(conc_err)) {     # true signal from perturbed concentrations
    pt_f <- rep(lnorm_mult(expN, conc_err$p_cv), each = n_pts)
    lt_f <- lnorm_mult(n_total, conc_err$x_cv)
    pl_mean <- KD$formula1(rep(lt_array, expN) * lt_f, kd, pt * pt_f)
  }
  noisy <- matrix(pl_mean + eps, nrow = n_pts, ncol = expN)
  kd1 <- conv1 <- kd2 <- conv2 <- numeric(expN)
  for (i in seq_len(expN)) {
    y <- noisy[, i]
    if (identical(start, "data")) {
      h <- half_max_conc(lt_array, y); s_kd <- h$x50; s_pt <- h$top
    } else { s_kd <- start * kd; s_pt <- start * pt }
    r1 <- KD$fit_f1(lt_array, y, s_kd, s_pt, paraRatio = 1)
    r2 <- KD$fit_f2(lt_array, y, s_kd, s_pt, paraRatio = 1)
    kd1[i] <- r1[["Kd"]]; conv1[i] <- r1[["conv"]]
    kd2[i] <- r2[["Kd"]]; conv2[i] <- r2[["conv"]]
  }
  st1 <- KD$fit_status(kd1, conv1, kd); st2 <- KD$fit_status(kd2, conv2, kd)
  nc  <- new.env(parent = emptyenv())
  res <- rbind(summarise_est(kd1, st1, kd, "Kd (Formula 1, exact)", B, null_cache = nc),
               summarise_est(kd2, st2, kd, "Kd (Formula 2, hyperbola)", B, null_cache = nc))
  if (return_raw) attr(res, "raw") <- list(kd1 = kd1, st1 = st1, kd2 = kd2, st2 = st2,
                                           lt = lt_array, y1 = noisy[, 1], lt_nominal = lt_nominal)
  res
}

# Data-derived starting values for the kinetic fits (no knowledge of the truth):
#   koff  - slope of log([PL]) against time in the dissociation data (points
#           above 5% of the group maximum; one intercept per [L]0 group);
#   pl0   - first dissociation point of each group;
#   pl_eq - mean of the last two association points of each group;
#   [P]0  - largest pl_eq;
#   kon   - median over groups of (ln2/t_half - koff)/[L]0, with t_half the
#           time at which the association data first reach pl_eq/2.
kin_data_start <- function(t_a, ya, g_a, l0_a, t_d, yd, g_d) {
  keep <- yd > 0.05 * ave(yd, g_d, FUN = max) & yd > 0
  koff <- tryCatch(-unname(coef(lm(log(yd[keep]) ~ factor(g_d[keep]) + t_d[keep]))[["t_d[keep]"]]),
                   error = function(e) NA_real_)
  if (!is.finite(koff) || koff <= 0) koff <- log(2) / median(t_d[t_d > 0])
  groups <- sort(unique(g_d))
  pl0  <- vapply(groups, function(j) yd[g_d == j][which.min(t_d[g_d == j])], numeric(1))
  pleq <- vapply(groups, function(j) { y <- ya[g_a == j][order(t_a[g_a == j])]; mean(tail(y, 2)) }, numeric(1))
  kon_g <- vapply(groups, function(j) {
    tt <- t_a[g_a == j]; y <- ya[g_a == j]; o <- order(tt); tt <- tt[o]; y <- y[o]
    k <- which(y >= pleq[j] / 2)[1]
    if (is.na(k) || k < 2) return(NA_real_)
    th <- tt[k - 1] + (pleq[j] / 2 - y[k - 1]) / (y[k] - y[k - 1]) * (tt[k] - tt[k - 1])
    (log(2) / th - koff) / l0_a[g_a == j][1]
  }, numeric(1))
  kon <- median(kon_g[is.finite(kon_g) & kon_g > 0])
  if (!is.finite(kon)) kon <- koff / median(l0_a)
  list(koff = koff, pl0 = pmax(pl0, 1e-12), pleq = pmax(pleq, 1e-12), p0 = max(pleq), kon = kon)
}

# -----------------------------------------------------------------------------
# 3. Kinetics module (kin-sim) — server loop of the application
# -----------------------------------------------------------------------------
run_kin <- function(p0 = 10, koff = 0.01, kon_M = 1e5, n_groups = 8L, time_pts = 10L,
                    repN = 1L, ratio = 0.025, expN = N_EXP, seed = 1L, start = 0.5,
                    noise = "additive", cv = 0.05,
                    B = KS_B_APP, return_raw = FALSE) {
  d <- KIN$build_kin_design(p0, koff, kon_M, n_groups, time_pts)
  kon <- kon_M * 1e-9
  set.seed(seed)
  t_a  <- rep(d$asso$t,  each = repN); pa <- rep(d$asso$pl,  each = repN)
  g_a  <- rep(d$asso$g,  each = repN); l0_a <- d$l0[g_a]
  t_d  <- rep(d$disso$t, each = repN); pd <- rep(d$disso$pl, each = repN)
  g_d  <- rep(d$disso$g, each = repN)
  n_a <- length(t_a); n_d <- length(t_d)
  noise_sd <- ratio * d$p0
  if (identical(noise, "additive")) {
    na <- matrix(rnorm(n_a * expN, sd = noise_sd), nrow = n_a)
    nd <- matrix(rnorm(n_d * expN, sd = noise_sd), nrow = n_d)
  } else {
    na <- matrix(rnorm(n_a * expN), nrow = n_a) * cv * pa
    nd <- matrix(rnorm(n_d * expN), nrow = n_d) * cv * pd
  }
  s <- if (is.numeric(start)) start else 0.5
  data_start <- identical(start, "data")
  koff_e <- conv_off <- numeric(expN)
  kon2 <- conv2 <- konp <- convp <- rep(NA_real_, expN)
  for (i in seq_len(expN)) {
    ya <- pa + na[, i]; yd <- pd + nd[, i]
    if (data_start) {
      ds <- kin_data_start(t_a, ya, g_a, l0_a, t_d, yd, g_d)
      st_pl0 <- ds$pl0; st_koff <- ds$koff; st_p0 <- ds$p0; st_pleq <- ds$pleq; st_kon <- ds$kon
    } else {
      st_pl0 <- d$pl1 * s; st_koff <- koff * s; st_p0 <- d$p0 * s; st_pleq <- d$pl1 * s; st_kon <- kon * s
    }
    r_off <- KIN$fit_disso_exp(t_d, yd, g_d, st_pl0, st_koff)
    koff_e[i] <- r_off[["est"]]; conv_off[i] <- r_off[["conv"]]
    if (identical(KIN$est_status(r_off[["est"]], r_off[["conv"]]), "ok")) {
      r2 <- KIN$fit_sec_order_exp(t_a, l0_a, g_a, ya, st_p0, r_off[["est"]], st_kon)
      rp <- KIN$fit_pseudo_exp(t_a, l0_a, g_a, ya, st_pleq, r_off[["est"]], st_kon)
      kon2[i] <- r2[["est"]]; conv2[i] <- r2[["conv"]]
      konp[i] <- rp[["est"]]; convp[i] <- rp[["conv"]]
    }
  }
  st_off <- KIN$est_status(koff_e, conv_off)
  st2 <- KIN$est_status(kon2, conv2); stp <- KIN$est_status(konp, convp)
  kd2 <- koff_e / kon2; kdp <- koff_e / konp
  st_kd2 <- KIN$kd_status(st_off, st2, kd2); st_kdp <- KIN$kd_status(st_off, stp, kdp)
  nc <- new.env(parent = emptyenv())
  kd_true <- koff / kon
  res <- rbind(
    summarise_est(koff_e, st_off, koff, "koff", B, "nonpos", nc),
    summarise_est(kon2 * 1e9, st2, kon_M, "kon (2nd-order)", B, "nonpos", nc),
    summarise_est(konp * 1e9, stp, kon_M, "kon (pseudo-1st-order)", B, "nonpos", nc),
    summarise_est(kd2, st_kd2, kd_true, "Kd = koff/kon (2nd-order)", B, "nonpos", nc),
    summarise_est(kdp, st_kdp, kd_true, "Kd = koff/kon (pseudo-1st-order)", B, "nonpos", nc))
  if (return_raw) attr(res, "raw") <- list(design = d, koff = koff_e, st_off = st_off,
                                           kon2 = kon2 * 1e9, st2 = st2,
                                           konp = konp * 1e9, stp = stp,
                                           kd2 = kd2, kdp = kdp,
                                           ya1 = pa + na[, 1], ta = t_a, ga = g_a)
  res
}

# -----------------------------------------------------------------------------
# 4. Competition module (comp-sim) — server loop of the application
# -----------------------------------------------------------------------------
run_comp <- function(p0 = 100, l0 = 75, kd = 100, ki = 100, n_conc = 9L, repN = 5L,
                     ratio = 0.025, expN = N_EXP, seed = 1L, mode = "default",
                     top = NA, dil = NA, start = 0.5,
                     noise = "additive", cv = 0.05, conc_err = NULL,
                     B = KS_B_APP, fit_logistic = TRUE, return_raw = FALSE) {
  ic <- COMP$inhibition_calc(p0, l0, kd, ki)
  i0 <- COMP$compute_i0_concs(p0, ki, l0, kd, n_conc, mode, top, dil)
  set.seed(seed)
  n_pts   <- repN * n_conc
  n_total <- n_pts * expN
  i0_rep  <- rep(i0, each = repN)
  pl_theo <- COMP$formula_competitive_pl(p0, l0, i0_rep, kd, ki)
  if (identical(noise, "additive")) {
    eps <- rnorm(n_total, sd = ratio * p0)
  } else {
    eps <- rnorm(n_total) * cv * rep(pl_theo, expN)
  }
  pl_mean <- rep(pl_theo, expN)
  if (!is.null(conc_err)) {
    p_f <- rep(lnorm_mult(expN, conc_err$p_cv), each = n_pts)
    i_f <- lnorm_mult(n_total, conc_err$x_cv)
    pl_mean <- COMP$formula_competitive_pl(p0 * p_f, l0, rep(i0_rep, expN) * i_f, kd, ki)
  }
  noisy <- array(pl_mean + eps, dim = c(repN, n_conc, expN))
  s <- if (is.numeric(start)) start else 0.5
  app <- app_conv <- ki_e <- ki_conv <- rep(NA_real_, expN)
  for (i in seq_len(expN)) {
    m <- noisy[, , i]
    if (identical(start, "data")) {
      # IC50 start: [I]0 at which the mean signal falls halfway between the means
      # at the lowest and highest [I]0 (log interpolation); [P]0 start from the
      # signal without inhibitor; Ki start from the IC50 start by Cheng-Prusoff.
      mm <- colMeans(m); top <- mm[1]; bot <- mm[length(mm)]; h <- (top + bot) / 2
      k <- which(mm <= h)[1]
      c0 <- if (is.na(k) || k < 2) median(i0) else
        10^(log10(i0[k - 1]) + (mm[k - 1] - h) / (mm[k - 1] - mm[k]) * (log10(i0[k]) - log10(i0[k - 1])))
      pl0 <- min(max(top, 1e-9), 0.999 * l0)
      st_app <- c0; st_p0 <- pl0 * (kd + l0 - pl0) / (l0 - pl0); st_ki <- c0 / (1 + l0 / kd)
    } else { st_app <- ic$app_IC50 * s; st_p0 <- p0 * s; st_ki <- ki * s }
    if (fit_logistic) {
      r1 <- COMP$fit_logistic_exp(m, i0, repN, st_app)
      app[i] <- r1[["est"]]; app_conv[i] <- r1[["conv"]]
    }
    r2 <- COMP$fit_ki_exp(m, i0, repN, l0_fixed = l0, kd_fixed = kd,
                          p0_init = st_p0, ki_init = st_ki)
    ki_e[i] <- r2[["est"]]; ki_conv[i] <- r2[["conv"]]
  }
  nc <- new.env(parent = emptyenv())
  st_ki <- COMP$fit_status(ki_e, ki_conv, ki)
  out <- list()
  if (fit_logistic) {
    st_app <- COMP$fit_status(app, app_conv, ic$app_IC50)
    ki_cp <- COMP$calc_ki_app1(l0, app, kd)
    ki_wg <- COMP$calc_ki_exact(p0, l0, app, kd)
    st_cp <- ifelse(st_app == "ok" & ki_cp <= 0, "boundary", st_app)
    st_wg <- ifelse(st_app %in% c("ok", "boundary") & ki_wg <= 0, "boundary", st_app)
    out <- list(
      summarise_est(app, st_app, ic$app_IC50, "apparent IC50 (logistic)", B, null_cache = nc),
      summarise_est(ki_cp, st_cp, ki, "Ki (Cheng-Prusoff)", B, null_cache = nc),
      summarise_est(ki_wg, st_wg, ki, "Ki (Wang's group equation)", B, null_cache = nc))
  }
  out[[length(out) + 1]] <- summarise_est(ki_e, st_ki, ki, "Ki (Wang equation, direct fit)",
                                          B, null_cache = nc)
  res <- do.call(rbind, out)
  attr(res, "ic") <- ic
  if (return_raw) attr(res, "raw") <- list(i0 = i0, app = app, ki_e = ki_e, st_ki = st_ki,
                                           ki_cp = if (fit_logistic) ki_cp, ki_wg = if (fit_logistic) ki_wg,
                                           y1 = as.vector(noisy[, , 1]), i0_rep = i0_rep)
  res
}

tag <- function(df, ...) { extra <- data.frame(...); cbind(extra[rep(1, nrow(df)), , drop = FALSE], df) }
save_csv <- function(df, name) {
  write.csv(df, file.path(OUT, name), row.names = FALSE)
  message("wrote ", name)
}
timed <- function(label, expr) {
  t0 <- Sys.time(); r <- force(expr)
  message(sprintf("%-40s %6.1f s", label, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  r
}

# =============================================================================
# A. Default examples of the manuscript (Section 3), B = 200 as in the modules
# =============================================================================
if ("base" %in% PARTS) {
  b1 <- timed("Kd default", run_kd())
  b2 <- timed("Kd Kd=10", run_kd(kd = 10))
  b3 <- timed("Kd Kd=1", run_kd(kd = 1))
  b4 <- timed("kin default", run_kin())
  b5 <- timed("kin P0=100", run_kin(p0 = 100))
  b6 <- timed("comp default", run_comp())
  base <- rbind(tag(b1, case = "Kd default"), tag(b2, case = "Kd = 10 nM"),
                tag(b3, case = "Kd = 1 nM"), tag(b4, case = "kin default"),
                tag(b5, case = "kin [P]0 = 100 nM"), tag(b6, case = "comp default"))
  save_csv(base, "A_default_examples.csv")
  ic <- attr(b6, "ic")
  save_csv(data.frame(app_IC50 = ic$app_IC50, IC50 = ic$IC50), "A_comp_exact_ic50.csv")
}

# =============================================================================
# B. Systematic evaluation (Reviewer 1, comment 3)
# =============================================================================
if ("grid" %in% PARTS) {
  g <- list()
  for (kd in c(1000, 100, 10, 1)) for (ratio in c(0.0125, 0.025, 0.05))
    for (rep in c(3L, 5L, 10L)) {
      r <- timed(sprintf("grid Kd=%g ratio=%g rep=%d", kd, ratio, rep),
                 run_kd(kd = kd, pt = 100, ratio = ratio, repN = rep))
      g[[length(g) + 1]] <- tag(r, module = "Kd", P_over_K = 100 / kd, noise = ratio, reps = rep)
    }
  save_csv(do.call(rbind, g), "B_grid_kd.csv")

  g <- list()
  for (p0 in c(1, 10, 100)) for (ratio in c(0.0125, 0.025, 0.05))
    for (rep in c(1L, 3L, 5L)) {
      r <- timed(sprintf("grid kin P0=%g ratio=%g rep=%d", p0, ratio, rep),
                 run_kin(p0 = p0, ratio = ratio, repN = rep))
      g[[length(g) + 1]] <- tag(r, module = "kinetics", P_over_K = p0 / 100, noise = ratio, reps = rep)
    }
  save_csv(do.call(rbind, g), "B_grid_kin.csv")

  g <- list()
  for (p0 in c(10, 100, 1000)) for (ratio in c(0.0125, 0.025, 0.05))
    for (rep in c(3L, 5L, 10L)) {
      r <- timed(sprintf("grid comp P0=%g ratio=%g rep=%d", p0, ratio, rep),
                 run_comp(p0 = p0, ratio = ratio, repN = rep))
      g[[length(g) + 1]] <- tag(r, module = "competition", P_over_K = p0 / 100, noise = ratio, reps = rep)
    }
  save_csv(do.call(rbind, g), "B_grid_comp.csv")
}

# =============================================================================
# C. Starting values (Reviewer 1, comment 5)
# =============================================================================
if ("start" %in% PARTS) {
  s <- list()
  for (st in list(0.1, 0.5, 2, 10, "data")) {
    lab <- if (is.character(st)) "data-derived" else paste0(st, " x true")
    s[[length(s) + 1]] <- tag(timed(paste("start Kd", lab), run_kd(start = st)),
                              module = "Kd", start = lab)
  }
  for (st in list(0.1, 0.5, 2, 10, "data")) {
    lab <- if (is.character(st)) "data-derived" else paste0(st, " x true")
    s[[length(s) + 1]] <- tag(timed(paste("start kin", lab), run_kin(start = st)),
                              module = "kinetics", start = lab)
    s[[length(s) + 1]] <- tag(timed(paste("start comp", lab), run_comp(start = st)),
                              module = "competition", start = lab)
  }
  save_csv(do.call(rbind, s), "C_start_values.csv")
}


# =============================================================================
# D. Error models (Reviewer 1, comment 7)
# =============================================================================
if ("noise" %in% PARTS) {
  s <- list()
  ce_p <- list(p_cv = 0.10, x_cv = 0)     # systematic [P] error, CV 10% per experiment
  ce_x <- list(p_cv = 0,    x_cv = 0.05)  # pipetting error in [L] or [I], CV 5% per point
  for (case in c("additive", "proportional", "conc_P", "conc_X")) {
    kd_r <- switch(case,
      additive     = run_kd(),
      proportional = run_kd(noise = "proportional", cv = 0.05),
      conc_P       = run_kd(conc_err = ce_p),
      conc_X       = run_kd(conc_err = ce_x))
    cp_r <- switch(case,
      additive     = run_comp(),
      proportional = run_comp(noise = "proportional", cv = 0.05),
      conc_P       = run_comp(conc_err = ce_p),
      conc_X       = run_comp(conc_err = ce_x))
    s[[length(s) + 1]] <- tag(kd_r, module = "Kd", error_model = case)
    s[[length(s) + 1]] <- tag(cp_r, module = "competition", error_model = case)
    if (case %in% c("additive", "proportional")) {
      kn_r <- if (case == "additive") run_kin() else run_kin(noise = "proportional", cv = 0.05)
      s[[length(s) + 1]] <- tag(kn_r, module = "kinetics", error_model = case)
    }
    message("noise case done: ", case)
  }
  # titration regime with a systematic [P] error
  s[[length(s) + 1]] <- tag(run_kd(kd = 10, conc_err = ce_p), module = "Kd (Kd = 10 nM)",
                            error_model = "conc_P")
  s[[length(s) + 1]] <- tag(run_kd(kd = 10), module = "Kd (Kd = 10 nM)", error_model = "additive")
  save_csv(do.call(rbind, s), "D_error_models.csv")
}

# =============================================================================
# E. Bootstrap KS test: B, seeds and number of simulated experiments
#    (Reviewer 1, comment 9). Directly fitted Ki of the competition example.
# =============================================================================
if ("boot" %in% PARTS) {
  # Each set of simulated experiments is fitted once; the KS test is then run on
  # the same estimates with the modules' B = 200 and with B = 1999.
  s <- list()
  lab <- "Ki (Wang equation, direct fit)"
  one <- function(N, seed) {
    r   <- timed(sprintf("boot comp N=%d seed=%d", N, seed),
                 run_comp(expN = N, seed = seed, fit_logistic = FALSE, B = KS_B_APP,
                          return_raw = TRUE))
    raw <- attr(r, "raw")
    r2  <- summarise_est(raw$ki_e, raw$st_ki, 100, lab, B = KS_B_CHECK)
    rbind(tag(r, N = N, seed = seed, B = KS_B_APP), tag(r2, N = N, seed = seed, B = KS_B_CHECK))
  }
  for (N in c(1000L, 10000L)) for (seed in 1:5) s[[length(s) + 1]] <- one(N, seed)
  s[[length(s) + 1]] <- one(100000L, 1L)
  out <- do.call(rbind, s)
  attr(out, "raw") <- NULL
  save_csv(out, "E_bootstrap_stability.csv")
}

# =============================================================================
# F. Comparison with published data: Nikolovska-Coleska et al. 2004,
#    Anal Biochem 332:261, Table 2 (XIAP BIR3, 5 nM fluorescent tracer,
#    Kd(tracer) = 17.92 nM). Ki of each peptide taken from the experiment at
#    [BIR3] = 30 nM (their exact equation); apparent IC50 predicted at 60, 120
#    and 240 nM with the exact competitive model of the competition module and
#    compared with the measured values. Concentrations in nM.
# =============================================================================
if ("valid" %in% PARTS) {
  meas <- data.frame(
    peptide = rep(c("AVPIAQKSE-OH", "ARPFAQKS-NH2", "AbuRPFK-NH2"), each = 4),
    P0      = rep(c(30, 60, 120, 240), 3),
    IC50_meas = c(1160, 2520, 3100, 8100,  240, 400, 730, 1810,  220, 390, 770, 1580),
    Ki_CP_reported = c(910, 2000, 2430, 6330, 190, 310, 570, 1410, 170, 310, 600, 1240),
    Ki_exact_reported = c(430, 570, 400, 550, 81, 82, 82, 110, 74, 79, 88, 95))
  L0 <- 5; KDt <- 17.92
  out <- list()
  for (pp in unique(meas$peptide)) {
    m  <- meas[meas$peptide == pp, ]
    # Ki from the 30 nM experiment with the module's Wang's-group conversion
    ki30 <- COMP$calc_ki_exact(30, L0, m$IC50_meas[m$P0 == 30], KDt)
    for (k in seq_len(nrow(m))) {
      ic <- COMP$inhibition_calc(m$P0[k], L0, KDt, ki30)
      out[[length(out) + 1]] <- data.frame(
        m[k, ], Ki_from_30nM = ki30,
        IC50_pred_exact = ic$app_IC50,
        IC50_pred_CP    = ki30 * (1 + L0 / KDt),
        Ki_CP_module    = COMP$calc_ki_app1(L0, m$IC50_meas[k], KDt),
        Ki_WG_module    = COMP$calc_ki_exact(m$P0[k], L0, m$IC50_meas[k], KDt),
        tracer_bound_frac = COMP$pl_no_inhibitor(m$P0[k], L0, KDt) / L0)
    }
  }
  v <- do.call(rbind, out)
  v$ratio_pred_meas <- v$IC50_pred_exact / v$IC50_meas
  save_csv(v, "F_validation_nikolovska_coleska.csv")
}

# =============================================================================
# G. Time-dependency module: default example and the incubation-time grid
# =============================================================================
if ("time" %in% PARTS) {
  kd_of <- function(f) unname(f[["kd"]])
  st <- TIME$compute_state(0.008, 1e-5, 6.1e5, 2, 20)
  tt <- data.frame(case = "default (2 h, 20 h)", t1_h = 2, t2_h = 20, kd_true = st$kd,
                   kd_app_t1 = kd_of(st$fit_t1), kd_app_t2 = kd_of(st$fit_t2),
                   status_t1 = st$st_t1, status_t2 = st$st_t2,
                   t95_h = st$eq$t95 / 3600, t99_h = st$eq$t99 / 3600)
  save_csv(tt, "G_time_default.csv")
  saveRDS(st, file.path(OUT, "G_time_default_state.rds"))
  # apparent Kd as a function of incubation time (default constants)
  th <- 10^seq(log10(0.5), log10(200), length.out = 60)
  curve <- do.call(rbind, lapply(th, function(h) {
    s2 <- TIME$compute_state(0.008, 1e-5, 6.1e5, h, h)
    data.frame(t_h = h, kd_app = kd_of(s2$fit_t1), status = s2$st_t1)
  }))
  curve$ratio <- curve$kd_app / st$kd
  save_csv(curve, "G_time_curve.csv")
}


# =============================================================================
# H. Figures 2-5 of the revised manuscript and Fig. S1 (replace the screenshots)
#    Needs the CSV files of parts grid, valid and time in OUT.
# =============================================================================
if ("figs" %in% PARTS) {
  COL <- c(exact = "#2a78d6", approx = "#eb6834", third = "#1baf7a")
  INK <- "#0b0b0b"; INK2 <- "#52514e"; GRID <- "#e6e5e1"
  th <- theme_classic(base_size = 9) +
    theme(axis.line = element_line(colour = INK2, linewidth = 0.3),
          axis.ticks = element_line(colour = INK2, linewidth = 0.3),
          axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK),
          plot.title = element_text(face = "bold", size = 9, colour = INK),
          legend.title = element_blank(), legend.key.height = unit(0.35, "cm"),
          legend.background = element_blank(), legend.text = element_text(size = 7.5),
          panel.grid.major.y = element_line(colour = GRID, linewidth = 0.25))
  log_breaks <- function(lo, hi) 10^seq(floor(log10(lo)), ceiling(log10(hi)))
  save_fig <- function(p, name, w = 7.2, h = 2.6) {
    ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
    ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
    message("wrote ", name)
  }
  panel_grid <- function(plots, widths = NULL) {
    # three ggplots side by side, without extra packages
    gl <- lapply(plots, ggplotGrob)
    widths <- if (is.null(widths)) rep(1, length(gl)) else widths
    lay <- grid::grid.layout(1, length(gl), widths = grid::unit(widths, "null"))
    function() {
      grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = lay))
      for (k in seq_along(gl)) {
        grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = k))
        grid::grid.draw(gl[[k]]); grid::popViewport()
      }
    }
  }
  save_grid <- function(drawer, name, w = 7.2, h = 2.6) {
    png(file.path(OUT, paste0(name, ".png")), width = w, height = h, units = "in", res = 300)
    drawer(); dev.off()
    pdf(file.path(OUT, paste0(name, ".pdf")), width = w, height = h); drawer(); dev.off()
    message("wrote ", name)
  }
  F1 <- "Formula 1 (exact)"; F2 <- "Formula 2 (hyperbola)"

  # ---- Fig. 2: Kd module --------------------------------------------------
  r  <- run_kd(return_raw = TRUE); raw <- attr(r, "raw")
  bc <- KD$compute_binding_curve(100, 100)
  cur <- rbind(data.frame(x = bc$lt, y = bc$pl, what = "total"),
               data.frame(x = bc$lf, y = bc$pl, what = "free"))
  cur <- cur[cur$x > 0, ]
  pts <- data.frame(x = raw$lt, y = raw$y1)
  pa <- ggplot() +
    geom_line(data = cur, aes(x, y, linetype = what), colour = INK, linewidth = 0.6) +
    geom_point(data = pts, aes(x, y), shape = 21, size = 1.3, stroke = 0.4,
               colour = INK2, fill = "white") +
    scale_x_log10(breaks = log_breaks(0.1, 1e4), labels = scales::label_number(drop0trailing = TRUE, big.mark = "")) +
    scale_linetype_manual(values = c(total = "solid", free = "22"), breaks = c("total", "free"),
                          labels = c(expression("vs [L]"[total]), expression("vs [L]"[free]))) +
    labs(title = expression(bold(a)~~"Saturation curve"), x = "Ligand concentration (nM)", y = "[PL] (nM)") +
    th + theme(legend.position = c(0.3, 0.85))
  dk <- rbind(data.frame(kd = raw$kd1[raw$st1 == "ok"], model = F1),
              data.frame(kd = raw$kd2[raw$st2 == "ok"], model = F2))
  pb <- ggplot(dk, aes(kd, fill = model)) +
    geom_histogram(bins = 60, colour = "white", linewidth = 0.2) +
    geom_vline(xintercept = 100, colour = INK2, linewidth = 0.4) +
    geom_vline(xintercept = 150, colour = INK2, linewidth = 0.4, linetype = "22") +
    annotate("text", x = 100, y = Inf, label = "true", vjust = 1.3, hjust = 1.1, size = 2.6, colour = INK2) +
    annotate("text", x = 150, y = Inf, label = "apparent", vjust = 1.3, hjust = 1.1, size = 2.6, colour = INK2) +
    scale_x_log10(breaks = c(80, 100, 125, 150, 175)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    scale_fill_manual(values = setNames(COL[1:2], c(F1, F2))) +
    guides(fill = guide_legend(nrow = 2)) +
    labs(title = expression(bold(b)~~"Fitted"~italic(K)[d]*", default settings"),
         x = expression(italic(K)[d]~"(nM, log scale)"), y = "Simulated experiments") +
    th + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
  g <- read.csv(file.path(OUT, "B_grid_kd.csv"))
  g <- g[g$noise == 0.025 & g$reps == 5, ]
  g$model <- ifelse(grepl("Formula 1", g$estimate), F1, F2)
  g$gm_rel <- g$gmean / g$truth
  pb100 <- g$pct_bound[g$P_over_K == 100 & g$model == F1]
  pc <- ggplot(g, aes(P_over_K, gm_rel, colour = model)) +
    geom_hline(yintercept = 1, colour = INK2, linewidth = 0.3) +
    geom_errorbar(aes(ymin = gm_rel / gsd_factor, ymax = gm_rel * gsd_factor), width = 0.12,
                  linewidth = 0.4, position = position_dodge(width = 0.25)) +
    geom_point(size = 1.8, position = position_dodge(width = 0.25)) +
    annotate("text", x = 70, y = 0.2, label = sprintf("%.1f%% of fits at zero,\nnot in the GM", pb100),
             size = 2.4, colour = INK2, hjust = 1, lineheight = 0.9) +
    scale_x_log10(breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100")) +
    scale_y_log10(breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100"), limits = c(0.1, 200)) +
    scale_colour_manual(values = setNames(COL[1:2], c(F1, F2))) +
    labs(title = expression(bold(c)~~"Titration regime"), x = expression("[P]"[total]/italic(K)[d]),
         y = expression("GM of fitted"~italic(K)[d]/"true"~italic(K)[d])) +
    th + theme(legend.position = c(0.38, 0.88))
  save_grid(panel_grid(list(pa, pb, pc)), "Fig2_kd_module")

  # ---- Fig. 3: kinetics module, [P]0 = 100 nM ----------------------------
  r  <- run_kin(p0 = 100, return_raw = TRUE); raw <- attr(r, "raw"); d <- raw$design
  ng <- d$n_groups; cols <- rev(grDevices::hcl.colors(ng + 3L, palette = "Blues 3")[seq_len(ng)])
  ca <- d$curve_a; ca$g <- factor(ca$g)
  sp <- data.frame(t = raw$ta, pl = raw$ya1, g = factor(raw$ga))
  lab <- paste0(signif(d$l0, 2))
  pa <- ggplot() +
    geom_line(data = ca, aes(t, pl, colour = g, linetype = model), linewidth = 0.45) +
    geom_point(data = sp, aes(t, pl, colour = g), size = 0.9) +
    scale_colour_manual(values = setNames(cols, seq_len(ng)), labels = lab, name = "[L]0 (nM)") +
    scale_linetype_manual(values = c("Exact 2nd-order" = "solid", "Pseudo-1st-order" = "22")) +
    guides(colour = "none") +
    labs(title = expression(bold(a)~~"Association,"~"[P]"[0]~"= 100 nM"), x = "Time (s)", y = "[PL] (nM)") +
    th + theme(legend.position = c(0.62, 0.15))
  K2 <- "2nd-order"; KP <- "pseudo-1st-order"
  dk <- rbind(data.frame(k = raw$kon2[raw$st2 == "ok"] / 1e5, model = K2),
              data.frame(k = raw$konp[raw$stp == "ok"] / 1e5, model = KP))
  pb <- ggplot(dk, aes(k, fill = model)) +
    geom_histogram(bins = 50, colour = "white", linewidth = 0.2, alpha = 0.85, position = "identity") +
    geom_vline(xintercept = 1, colour = INK2, linewidth = 0.4) +
    scale_fill_manual(values = setNames(COL[1:2], c(K2, KP))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = expression(bold(b)~~"Fitted"~italic(k)[on]), x = expression(italic(k)[on]~"("*10^5~M^-1~s^-1*")"), y = "Simulated experiments") +
    th + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
  g <- read.csv(file.path(OUT, "B_grid_kin.csv"))
  g <- g[g$noise == 0.025 & g$reps == 1 & grepl("^kon", g$estimate), ]
  g$model <- ifelse(grepl("2nd", g$estimate), K2, KP); g$P0 <- g$P_over_K * 100
  g$gm_rel <- g$gmean / g$truth
  pc <- ggplot(g, aes(P0, gm_rel, colour = model)) +
    geom_hline(yintercept = 1, colour = INK2, linewidth = 0.3) +
    geom_errorbar(aes(ymin = gm_rel / gsd_factor, ymax = gm_rel * gsd_factor), width = 0.12,
                  linewidth = 0.4, position = position_dodge(width = 0.25)) +
    geom_point(size = 1.8, position = position_dodge(width = 0.25)) +
    scale_x_log10(breaks = c(1, 10, 100)) +
    scale_colour_manual(values = setNames(COL[1:2], c(K2, KP))) +
    labs(title = expression(bold(c)~~"Bias against [P]"[0]), x = expression("[P]"[0]~"(nM)"),
         y = expression("GM of fitted"~italic(k)[on]/"true"~italic(k)[on])) +
    th + theme(legend.position = c(0.35, 0.88))
  save_grid(panel_grid(list(pa, pb, pc)), "Fig3_kinetics_module")

  # ---- Fig. 4: competition module, default --------------------------------
  r  <- run_comp(return_raw = TRUE); raw <- attr(r, "raw"); ic <- attr(r, "ic")
  cc <- COMP$compute_ic50_curve(100, 75, 100, 100, raw$i0)
  cur <- rbind(data.frame(x = cc$i0_total, y = cc$pl, what = "total"),
               data.frame(x = cc$i_free,   y = cc$pl, what = "free"))
  cur <- cur[cur$x > 0, ]
  pts <- data.frame(x = raw$i0_rep, y = raw$y1)
  pa <- ggplot() +
    geom_line(data = cur, aes(x, y, linetype = what), colour = INK, linewidth = 0.6) +
    geom_point(data = pts, aes(x, y), shape = 21, size = 1.3, stroke = 0.4, colour = INK2, fill = "white") +
    annotate("segment", x = c(ic$IC50, ic$app_IC50), xend = c(ic$IC50, ic$app_IC50), y = -Inf,
             yend = max(cc$pl) * 0.5, colour = INK2, linewidth = 0.3, linetype = c("22", "solid")) +
    annotate("text", x = ic$app_IC50 * 1.6, y = max(cc$pl) * 0.62, hjust = 0, size = 2.5, colour = INK2,
             label = "apparent~IC[50]~'(total)'", parse = TRUE) +
    annotate("text", x = ic$IC50 / 1.6, y = max(cc$pl) * 0.38, hjust = 1, size = 2.5, colour = INK2,
             label = "IC[50]~'(free)'", parse = TRUE) +
    scale_x_log10(breaks = 10^seq(-1, 5, 2), labels = scales::label_number(drop0trailing = TRUE, big.mark = "")) +
    scale_linetype_manual(values = c(total = "solid", free = "22"), breaks = c("total", "free"),
                          labels = c(expression("vs [I]"[total]), expression("vs [I]"[free]))) +
    labs(title = expression(bold(a)~~"Inhibition curve"), x = "Inhibitor concentration (nM)", y = "[PL] (nM)") +
    th + theme(legend.position = c(0.25, 0.25))
  CP <- "Cheng\u2013Prusoff conversion"; WG <- "Wang's group conversion"; DF <- "Direct fit, Wang equation"
  dk <- rbind(data.frame(k = raw$ki_cp[is.finite(raw$ki_cp) & raw$ki_cp > 0], m = CP),
              data.frame(k = raw$ki_wg[is.finite(raw$ki_wg) & raw$ki_wg > 0], m = WG),
              data.frame(k = raw$ki_e[raw$st_ki == "ok"], m = DF))
  dk$m <- factor(dk$m, levels = c(DF, WG, CP))
  pb <- ggplot(dk, aes(k, fill = m)) +
    geom_histogram(bins = 70, colour = "white", linewidth = 0.15, alpha = 0.8, position = "identity") +
    geom_vline(xintercept = 100, colour = INK2, linewidth = 0.4) +
    scale_x_log10(breaks = c(50, 100, 200, 400)) +
    scale_fill_manual(values = setNames(COL[c(1, 3, 2)], c(DF, WG, CP))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    guides(fill = guide_legend(nrow = 3)) +
    labs(title = expression(bold(b)~~italic(K)[i]~"from the same experiments"),
         x = expression(italic(K)[i]~"(nM, log scale)"), y = "Simulated experiments") +
    th + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
  kv <- raw$ki_e[raw$st_ki == "ok"]
  qq <- function(v, lab) { z <- sort((v - mean(v)) / sd(v)); n <- length(z)
    data.frame(theo = qnorm((seq_len(n) - 0.5) / n), obs = z, scale = lab) }
  qd <- rbind(qq(kv, "Ki"), qq(log10(kv), "log10 Ki"))
  ksl <- r[r$estimate == "Ki (Wang equation, direct fit)", ]
  pc <- ggplot(qd, aes(theo, obs, colour = scale)) +
    geom_abline(intercept = 0, slope = 1, colour = INK2, linewidth = 0.3) +
    geom_point(size = 0.6, alpha = 0.7) +
    scale_colour_manual(values = c("Ki" = COL[[2]], "log10 Ki" = COL[[1]]), breaks = c("Ki", "log10 Ki"),
                        labels = c(bquote(italic(K)[i]~"(D = "*.(sprintf("%.3f", ksl$D_lin))*")"),
                                   bquote(log[10]~italic(K)[i]~"(D = "*.(sprintf("%.3f", ksl$D_log))*")"))) +
    labs(title = expression(bold(c)~~"Normal Q-Q, direct fit"), x = "Normal quantile", y = "Standardised estimate") +
    th + theme(legend.position = c(0.35, 0.85))
  save_grid(panel_grid(list(pa, pb, pc)), "Fig4_competition_module")

  # ---- Fig. 5: time dependency --------------------------------------------
  st <- readRDS(file.path(OUT, "G_time_default_state.rds"))
  xs <- 10^seq(log10(2e-4), log10(3), length.out = 400)
  cur <- rbind(
    data.frame(x = xs, y = TIME$formula1(xs, st$p0, st$kd) / st$p0, what = "equilibrium"),
    data.frame(x = xs, y = TIME$formula_second_order_kin(20 * 3600, xs, st$p0, st$koff, st$kon) / st$p0, what = "20 h"),
    data.frame(x = xs, y = TIME$formula_second_order_kin(2 * 3600, xs, st$p0, st$koff, st$kon) / st$p0, what = "2 h"))
  cur$what <- factor(cur$what, levels = c("equilibrium", "20 h", "2 h"))
  pts <- rbind(data.frame(x = st$l0_t1, y = st$pl_t1 / st$p0, what = "2 h"),
               data.frame(x = st$l0_t2, y = st$pl_t2 / st$p0, what = "20 h"))
  pts$what <- factor(pts$what, levels = levels(cur$what))
  tcol <- c("equilibrium" = INK, "20 h" = COL[[1]], "2 h" = COL[[2]])
  pa <- ggplot() +
    geom_line(data = cur, aes(x, y, colour = what), linewidth = 0.6) +
    geom_point(data = pts, aes(x, y, colour = what), size = 1.1) +
    scale_colour_manual(values = tcol) +
    scale_x_log10(breaks = 10^(-3:0), labels = c("0.001", "0.01", "0.1", "1")) +
    labs(title = expression(bold(a)~~"Saturation read at 2 h and 20 h"), x = expression("[L]"[total]~"(nM)"), y = "Fraction of protein bound") +
    th + theme(legend.position = c(0.2, 0.8))
  tc <- read.csv(file.path(OUT, "G_time_curve.csv"))
  t_half <- log(2) / st$koff / 3600
  pb <- ggplot(tc, aes(t_h, ratio)) +
    geom_hline(yintercept = 1, colour = INK2, linewidth = 0.3) +
    geom_vline(xintercept = c(st$eq$t95, st$eq$t99) / 3600, colour = INK2, linewidth = 0.3, linetype = "22") +
    geom_vline(xintercept = 5 * t_half, colour = INK2, linewidth = 0.3, linetype = "dotted") +
    geom_line(colour = INK, linewidth = 0.6) +
    geom_point(data = data.frame(t_h = c(2, 20), ratio = c(st$fit_t1[["kd"]], st$fit_t2[["kd"]]) / st$kd),
               aes(t_h, ratio), colour = COL[c(2, 1)], size = 2) +
    annotate("text", x = st$eq$t95 / 3600, y = 30, label = "95%", angle = 90, vjust = -0.4, size = 2.5, colour = INK2) +
    annotate("text", x = st$eq$t99 / 3600, y = 30, label = "99%", angle = 90, vjust = -0.4, size = 2.5, colour = INK2) +
    annotate("text", x = 5 * t_half, y = 30, label = "5 half-lives", angle = 90, vjust = 1.4, size = 2.5, colour = INK2) +
    scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 20, 50, 100, 200), labels = c("0.5", "1", "2", "5", "10", "20", "50", "100", "200")) +
    scale_y_log10(breaks = c(1, 2, 5, 10, 20, 50), labels = c("1", "2", "5", "10", "20", "50")) +
    labs(title = expression(bold(b)~~"Apparent"~italic(K)[d]~"against incubation time"), x = "Incubation time (h)",
         y = expression("Apparent"~italic(K)[d]/"true"~italic(K)[d])) +
    th
  save_grid(panel_grid(list(pa, pb)), "Fig5_time_module", h = 2.7)

  # ---- Fig. S1: comparison with Nikolovska-Coleska et al. 2004 -------------
  v <- read.csv(file.path(OUT, "F_validation_nikolovska_coleska.csv"))
  L0 <- 5; KDt <- 17.92
  pg <- seq(20, 300, length.out = 100)
  lines <- do.call(rbind, lapply(unique(v$peptide), function(pp) {
    ki <- v$Ki_from_30nM[v$peptide == pp][1]
    ic30 <- v$IC50_meas[v$peptide == pp & v$P0 == 30]
    rbind(data.frame(peptide = pp, P0 = pg, IC50 = COMP$inhibition_calc(pg, L0, KDt, ki)$app_IC50 / 1000,
                     model = "Exact competitive model"),
          data.frame(peptide = pp, P0 = pg, IC50 = ic30 / 1000, model = "Cheng\u2013Prusoff"))
  }))
  pcol <- setNames(COL[1:3], unique(v$peptide))
  v$peptide <- factor(v$peptide, levels = unique(v$peptide))
  lines$peptide <- factor(lines$peptide, levels = levels(v$peptide))
  p6 <- ggplot() +
    geom_line(data = lines, aes(P0, IC50, colour = peptide, linetype = model), linewidth = 0.55) +
    geom_point(data = v, aes(P0, IC50_meas / 1000, colour = peptide), size = 2) +
    scale_colour_manual(values = pcol) +
    scale_linetype_manual(values = c("Exact competitive model" = "solid", "Cheng\u2013Prusoff" = "22")) +
    scale_x_log10(breaks = c(30, 60, 120, 240)) +
    scale_y_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10), labels = c("0.1", "0.2", "0.5", "1", "2", "5", "10")) +
    labs(x = "[XIAP BIR3] (nM)", y = expression("Apparent IC"[50]~"("*mu*"M)"), colour = NULL, linetype = NULL) +
    th + theme(legend.position = "right")
  save_fig(p6, "FigS1_validation", w = 5.2, h = 2.8)
}

message("done")
