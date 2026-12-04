"""BCV 2.0 — numerical accuracy test, step 2 of 2 (Python, mpmath).

Recomputes the values written by numerical_accuracy_values.R with 60-digit
arithmetic, from formulas written independently of the R code (textbook forms,
whose cancellation is harmless at 60 digits; the competitive equilibrium is
solved by bisection on the mass balance), and reports the maximum and the 99th
percentile of the relative error of each routine.

Usage: python numerical_accuracy_reference.py <csv_dir>
"""
import csv
import sys
from pathlib import Path

from mpmath import mp, mpf, sqrt, exp, log

mp.dps = 60
DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "accuracy_out")


def rows(name):
    with open(DIR / name, newline="") as fh:
        return [{k: v.strip() for k, v in r.items()} for r in csv.DictReader(fh)]


def quad_small_root(p, l, kd):
    s = p + l + kd
    return (s - sqrt(s * s - 4 * p * l)) / 2


def second_order(t, l0, p0, koff, kon):
    kd = koff / kon
    s = p0 + l0 + kd
    r = sqrt(s * s - 4 * p0 * l0)
    pl1, pl2 = (s - r) / 2, (s + r) / 2
    e = exp(kon * (pl1 - pl2) * t)
    return pl1 * pl2 * (1 - e) / (pl2 - pl1 * e)


def time_to_fraction(f, l0, p0, koff, kon):
    kd = koff / kon
    s = p0 + l0 + kd
    r = sqrt(s * s - 4 * p0 * l0)
    pl1, pl2 = (s - r) / 2, (s + r) / 2
    return log((pl2 - f * pl1) / (pl2 * (1 - f))) / (kon * (pl2 - pl1))


def competitive_pl(p0, l0, i0, kd, ki):
    # free protein P from P + P*L0/(Kd+P) + P*I0/(Ki+P) = P0 (increasing in P)
    lo, hi = mpf(0), p0
    for _ in range(400):
        mid = (lo + hi) / 2
        f = mid + mid * l0 / (kd + mid) + mid * i0 / (ki + mid) - p0
        if f > 0:
            hi = mid
        else:
            lo = mid
    p = (lo + hi) / 2
    return p * l0 / (kd + p)


def ic50s(p0, l0, kd, ki):
    pl0 = quad_small_root(p0, l0, kd)
    pl50 = pl0 / 2
    p_free = pl50 * kd / (l0 - pl50)
    pi = p0 - p_free - pl50
    i_free = pi * ki / p_free
    return i_free + pi, i_free


def rel(a, b):
    return abs(mpf(a) - b) / abs(b)


def report(name, errs):
    errs = sorted(errs)
    n = len(errs)
    p99 = errs[int(0.99 * (n - 1))]
    print(f"{name:42s} n = {n:5d}   max = {float(errs[-1]):.2e}   99th pct = {float(p99):.2e}")
    return float(errs[-1])


M = mpf
out = {}
e = [rel(r["PL"], quad_small_root(M(r["Pt"]), M(r["Lt"]), M(r["Kd"]))) for r in rows("acc_formula1.csv")]
out["formula1"] = report("Equilibrium [PL], quadratic", e)

e = [rel(r["PL"], second_order(M(r["t"]), M(r["L0"]), M(r["P0"]), M(r["koff"]), M(r["kon_M"]) * mpf("1e-9")))
     for r in rows("acc_second_order.csv")]
out["second_order"] = report("Exact 2nd-order association [PL](t)", e)

e = [rel(r["t"], time_to_fraction(M(r["frac"]), M(r["L0"]), M(r["P0"]), M(r["koff"]), M(r["kon_M"]) * mpf("1e-9")))
     for r in rows("acc_time_to_fraction.csv")]
out["time_to_fraction"] = report("Time to 95%/99% of equilibrium", e)

e = [rel(r["PL"], competitive_pl(M(r["P0"]), M(r["L0"]), M(r["I0"]), M(r["Kd"]), M(r["Ki"])))
     for r in rows("acc_competitive_pl.csv")]
out["competitive"] = report("Competitive [PL] (Wang cubic + Newton)", e)

ea, ei = [], []
for r in rows("acc_ic50.csv"):
    app, free = ic50s(M(r["P0"]), M(r["L0"]), M(r["Kd"]), M(r["Ki"]))
    ea.append(rel(r["app_IC50"], app))
    ei.append(rel(r["IC50"], free))
out["app_ic50"] = report("Exact apparent IC50", ea)
out["ic50"] = report("Exact IC50", ei)
print(f"overall maximum relative error: {max(out.values()):.2e}")
