# =============================================================================
# BCV 2.0 — numerical accuracy test, step 1 of 2 (R)
#
# Draws 3000 random parameter sets per routine, log-uniformly over the input
# ranges of the applications, evaluates the double-precision routines of the
# Shiny apps (sourced unchanged from src/shiny-apps/*/app.R) and writes inputs
# and results with 17 significant digits. Step 2 (numerical_accuracy_reference.py)
# recomputes every value with 60-digit arithmetic (mpmath) and reports the
# relative errors.
#
# Usage (from the repository root):
#   Rscript src/scripts/numerical_accuracy_values.R . accuracy_out
#   python src/scripts/numerical_accuracy_reference.py accuracy_out
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
REPO <- if (length(args) >= 1) args[1] else "."
OUT  <- if (length(args) >= 2) args[2] else "accuracy_out"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({ library(ggplot2); library(minpack.lm) })

load_app <- function(app) {
  env <- new.env(parent = globalenv())
  for (e in parse(file.path(REPO, "src", "shiny-apps", app, "app.R"), keep.source = FALSE)) {
    if (is.call(e)) {
      fn <- paste(deparse(e[[1]]), collapse = "")
      if (fn == "library" && as.character(e[[2]]) %in% c("shiny", "bslib")) next
      if (fn == "shinyApp") next
      if (fn %in% c("<-", "=") && paste(deparse(e[[2]]), collapse = "") %in% c("ui", "server")) next
    }
    eval(e, env)
  }
  env
}
KD <- load_app("kd-sim"); KIN <- load_app("kin-sim")
COMP <- load_app("comp-sim"); TIME <- load_app("time-sim")

N <- 3000L
set.seed(20261124)
lu <- function(n, lo, hi) 10^runif(n, log10(lo), log10(hi))
# Draw parameter sets until N satisfy the input limits of the applications
# (kd-sim, time-sim: [P]total/Kd <= 1000; comp-sim: [P]0/Ki <= 1000).
draw <- function(gen, ok) {
  d <- gen(4L * N); d <- d[ok(d), , drop = FALSE]
  while (nrow(d) < N) { e <- gen(4L * N); d <- rbind(d, e[ok(e), , drop = FALSE]) }
  d[seq_len(N), , drop = FALSE]
}
w  <- function(df, name) write.csv(format(df, digits = 17), file.path(OUT, name), row.names = FALSE)

# Ranges (nM, s^-1, M^-1 s^-1, s), as allowed by the applications
C_LO <- 0.001; C_HI <- 50000          # [P], [L], Kd, Ki
T_LO <- 1e-4;  T_HI <- 1e7            # titrant concentrations incl. dilution tops
KOFF <- c(1e-6, 1); KON <- c(1e3, 1e8)

# 1. Equilibrium [PL] (Formula 1, kd-sim)
d1 <- draw(function(n) data.frame(Lt = lu(n, T_LO, T_HI), Kd = lu(n, C_LO, C_HI), Pt = lu(n, C_LO, C_HI)),
           function(d) d$Pt / d$Kd <= 1000)
d1$PL <- KD$formula1(d1$Lt, d1$Kd, d1$Pt)
w(d1, "acc_formula1.csv")

# 2. Exact 2nd-order association (kin-sim), times from 1 ms to 1e8 s
d2 <- data.frame(t = lu(N, 1e-3, 1e8), L0 = lu(N, C_LO, T_HI), P0 = lu(N, C_LO, C_HI),
                 koff = lu(N, KOFF[1], KOFF[2]), kon_M = lu(N, KON[1], KON[2]))
d2$PL <- KIN$formula_second_order_kin_group(d2$t, d2$L0, d2$P0, d2$koff, d2$kon_M * 1e-9)
w(d2, "acc_second_order.csv")

# 3. Time to 95% / 99% of equilibrium (time-sim, closed-form inverse)
d3 <- draw(function(n) data.frame(frac = sample(c(0.95, 0.99), n, TRUE), L0 = lu(n, C_LO, T_HI),
                 P0 = lu(n, C_LO, C_HI), koff = lu(n, KOFF[1], KOFF[2]),
                 kon_M = lu(n, KON[1], KON[2])),
           function(d) d$P0 / (d$koff / (d$kon_M * 1e-9)) <= 1000)
d3$t <- TIME$time_to_fraction(d3$frac, d3$L0, d3$P0, d3$koff, d3$kon_M * 1e-9)
w(d3, "acc_time_to_fraction.csv")

# 4. Competitive equilibrium [PL] (comp-sim, Wang cubic + Newton refinement)
d4 <- draw(function(n) data.frame(P0 = lu(n, C_LO, C_HI), L0 = lu(n, C_LO, C_HI), I0 = lu(n, T_LO, 1e9),
                 Kd = lu(n, C_LO, C_HI), Ki = lu(n, C_LO, C_HI)),
           function(d) d$P0 / d$Ki <= 1000)
d4$PL <- COMP$formula_competitive_pl(d4$P0, d4$L0, d4$I0, d4$Kd, d4$Ki)
w(d4, "acc_competitive_pl.csv")

# 5. Exact apparent IC50 and IC50 (comp-sim, closed form)
d5 <- draw(function(n) data.frame(P0 = lu(n, C_LO, C_HI), L0 = lu(n, C_LO, C_HI),
                 Kd = lu(n, C_LO, C_HI), Ki = lu(n, C_LO, C_HI)),
           function(d) d$P0 / d$Ki <= 1000)
ic <- COMP$inhibition_calc(d5$P0, d5$L0, d5$Kd, d5$Ki)
d5$app_IC50 <- ic$app_IC50; d5$IC50 <- ic$IC50
w(d5, "acc_ic50.csv")
message("wrote 5 files to ", OUT)
