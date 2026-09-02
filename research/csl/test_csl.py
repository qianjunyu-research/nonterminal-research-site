"""Gate 0 test suite for csl_core.

Exits nonzero if any check fails, so it can gate a freeze.
"""
import sys
import warnings

import numpy as np

from csl_core import (ONE_SIDED, TWO_SIDED, HBAR, Y_SERIES_SWITCH,
                      S_ff_csl, geometric_factor, mass, eta_zheng,
                      S_ff_from_eta, heating_power_free_1d, lambda_exclusion)

_FAILED = []


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))
    if not ok:
        _FAILED.append(name)
    return ok


# ---------------------------------------------------------------- G0.1 scaling
a = S_ff_csl(1e-8, 1e-7, 71.5e-9, 2200.)
check("linear in lambda", np.isclose(S_ff_csl(2e-8, 1e-7, 71.5e-9, 2200.), 2 * a, rtol=1e-12))
check("scales as rho^2", np.isclose(S_ff_csl(1e-8, 1e-7, 71.5e-9, 4400.), 4 * a, rtol=1e-12))

# ------------------------------------------------------------- G0.2 asymptotics
y = 1e-3
R = y * 1e-7
check("R<<rC -> K=y^4/6", np.isclose(geometric_factor(R, 1e-7), y**4 / 6, rtol=1e-6),
      f"K={geometric_factor(R, 1e-7):.3e}")
check("R>>rC -> K->1", np.isclose(geometric_factor(1e-5, 1e-8), 1.0, rtol=1e-5),
      f"K={geometric_factor(1e-5, 1e-8):.8f}")

s1 = S_ff_csl(1e-8, 1e-5, 1e-8, 2200.)
s2 = S_ff_csl(1e-8, 1e-5, 2e-8, 2200.)
check("R<<rC -> S~R^6 (m^2)", np.isclose(s2 / s1, 64., rtol=1e-4), f"ratio={s2/s1:.3f}")

s3 = S_ff_csl(1e-8, 1e-9, 1e-7, 2200.)
s4 = S_ff_csl(1e-8, 1e-9, 2e-7, 2200.)
check("R>>rC -> S~R^2 (surface)", np.isclose(s4 / s3, 4., rtol=1e-3), f"ratio={s4/s3:.3f}")

# -------------------------------------------------------------- G0.3 stability
for yy in [1e-3, 1e-4]:
    Rn = yy * 1e-7
    naive = 1 - 2 / yy**2 + np.exp(-yy**2) * (1 + 2 / yy**2)
    check(f"stable at R/rC={yy:.0e}", geometric_factor(Rn, 1e-7) > 0,
          f"patched={geometric_factor(Rn, 1e-7):.3e} naive={naive:.3e}")

# Branches must agree where they meet, or the switch point hides a step.
ysw = Y_SERIES_SWITCH
closed_at_switch = 1 - 2 / ysw**2 + np.exp(-ysw**2) * (1 + 2 / ysw**2)
series_at_switch = geometric_factor(ysw * (1 - 1e-12) * 1e-7, 1e-7)
rel = abs(series_at_switch - closed_at_switch) / closed_at_switch
check("branches agree at switch point", rel < 1e-6, f"rel_diff={rel:.2e}")

# Degenerate and vectorised inputs must not raise, warn, or return NaN.
with warnings.catch_warnings():
    warnings.simplefilter("error")
    try:
        vals = geometric_factor(np.array([0.0, 1e-30, 1e-9, 1e-7, 1e-3]), 1e-7)
        clean = np.all(np.isfinite(vals)) and np.all(vals >= 0)
        check("no warnings / finite over 30 decades of y", clean, f"K={np.array2string(vals, precision=3)}")
    except Warning as exc:
        check("no warnings / finite over 30 decades of y", False, f"raised {exc!r}")

# --------------------------------------------- G0.4 transcription checksum only
S = S_ff_csl(1e-8, 1e-7, 71.5e-9, 2200.)
check("checksum S_ff (one-sided)", np.isclose(S, 3.5665e-44, rtol=1e-3),
      f"S_ff={S:.4e} N^2/Hz")

# ----------------------------------------------------- G0.5 convention algebra
check("one-sided = 2 x two-sided",
      np.isclose(S_ff_csl(1e-8, 1e-7, 71.5e-9, 2200., convention=ONE_SIDED),
                 2 * S_ff_csl(1e-8, 1e-7, 71.5e-9, 2200., convention=TWO_SIDED), rtol=1e-15))

try:
    S_ff_csl(1e-8, 1e-7, 71.5e-9, 2200., convention="rms")
    check("unknown convention rejected", False, "no exception raised")
except ValueError:
    check("unknown convention rejected", True)

# dE/dt must be convention-consistent: S1/(4m) == S2/(2m)
m_test = mass(71.5e-9, 2200.)
p1 = heating_power_free_1d(S_ff_csl(1e-8, 1e-7, 71.5e-9, 2200., convention=ONE_SIDED),
                           m_test, convention=ONE_SIDED)
p2 = heating_power_free_1d(S_ff_csl(1e-8, 1e-7, 71.5e-9, 2200., convention=TWO_SIDED),
                           m_test, convention=TWO_SIDED)
check("heating rate independent of convention", np.isclose(p1, p2, rtol=1e-15),
      f"dE/dt={p1:.3e} W")

# ------------------------------- G0.6 independent cross-check vs Zheng Eq. (3)
# hbar^2 * eta (paper, written in m) must equal S_ff two-sided (code, in rho)
# for every y where the paper's unpatched closed form is still numerically
# meaningful. This is a transcription test between two differently-written
# algebraic forms, not a restatement of one.
ok_all, worst = True, 0.0
for yv in [0.3, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0]:
    rC_v, R_v, rho_v = 1e-7, yv * 1e-7, 1.1e3
    lhs = S_ff_from_eta(eta_zheng(1e-8, rC_v, R_v, mass(R_v, rho_v)), convention=TWO_SIDED)
    rhs = S_ff_csl(1e-8, rC_v, R_v, rho_v, convention=TWO_SIDED)
    d = abs(lhs - rhs) / rhs
    worst = max(worst, d)
    ok_all &= d < 1e-10
check("Zheng Eq.(3) == code (two-sided), 0.3<=y<=30", ok_all, f"worst rel_diff={worst:.2e}")

# The unpatched closed form must be shown to FAIL where ours does not, so
# nobody later "simplifies" the series branch away. Note the failure mode: it
# does not go to zero in the paper's grouping, it silently OVERESTIMATES --
# which in an exclusion calculation yields a bound that looks fine and is far
# too aggressive. Zero would at least be obvious.
for yy, floor in [(1e-3, 50.0), (1e-4, 1e6)]:
    rC_d, R_d = 1e-7, yy * 1e-7
    paper = S_ff_from_eta(eta_zheng(1e-8, rC_d, R_d, mass(R_d, 1.1e3)), convention=TWO_SIDED)
    patched = S_ff_csl(1e-8, rC_d, R_d, 1.1e3, convention=TWO_SIDED)
    blowup = paper / patched
    check(f"unpatched form unusable at y={yy:.0e} (patched is sound)",
          blowup > floor and patched > 0.0,
          f"unpatched/patched={blowup:.3e}")

# --------------------------------------------------- G0.7 lambda_exclusion API
lam_back = lambda_exclusion([1e-7], 71.5e-9, 2200., a, convention=ONE_SIDED)[0]
check("lambda_exclusion inverts S_ff_csl", np.isclose(lam_back, 1e-8, rtol=1e-12),
      f"lambda={lam_back:.6e}")

print()
if _FAILED:
    print(f"GATE 0 FAILED: {len(_FAILED)} check(s) -> " + "; ".join(_FAILED))
    sys.exit(1)
print("GATE 0 PASSED: all checks green")
sys.exit(0)
