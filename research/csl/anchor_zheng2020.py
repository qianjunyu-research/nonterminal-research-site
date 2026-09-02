"""Gate 1 + Gate 2: extraction ledger and contour reproduction for the primary
anchor.

Anchor
------
D. Zheng, Y. Leng, X. Kong, R. Li, Z. Wang, X. Luo, J. Zhao, C.-K. Duan,
P. Huang, J. Du, M. Carlesso, A. Bassi,
"Room temperature test of the continuous spontaneous localization model using
a levitated micro-oscillator", Phys. Rev. Research 2, 013057 (2020).
Preprint: arXiv:1907.06896. All values below were read from the full text of
the preprint, not from any review or summary.

Every row of LEDGER is (value, unit, where-it-came-from, extracted|computed).
"""
import numpy as np

from csl_core import (ONE_SIDED, TWO_SIDED, HBAR, S_ff_csl, eta_zheng, mass,
                      S_ff_from_eta, lambda_exclusion)

# --------------------------------------------------------------------- Gate 1
LEDGER = [
    ("geometry",   "sphere",            "-",          "Eq.(2)-(3): mu_s(k)=3m[sin(kR)-kR cos(kR)]/(kR)^3", "extracted"),
    ("material",   "polyethylene glycol", "-",        "Sec. 'The oscillator is a micro-sphere of polyethylene glycol'", "extracted"),
    ("R",          1.0e-6,              "m",          "'radius R=1.0 um, corresponding to 4.7 pg'; Fig.1(c) caption", "extracted"),
    ("rho",        1.1e3,               "kg/m^3",     "'its density is 1.1x10^3 kg/m^3'", "extracted"),
    ("m_stated",   4.7e-15,             "kg",         "'radius R=1.0 um, corresponding to 4.7 pg (~2.8x10^12 amu)'", "extracted"),
    ("sqrt_dS",    3.3e-20,             "N/rtHz",     "'We obtain the upper bound sqrt(dS_total) < 3.3e-20 N/sqrt(Hz)'; Table 1 sigma column", "extracted"),
    ("CL",         0.95,                "-",          "Table 1 caption: 'standard deviations at 95% confidence level'", "extracted"),
    ("psd_conv",   TWO_SIDED,           "-",          "<f_th(t)f_th(s)>=S_th d(t-s) with S_th=2*gamma*m*kB*T_env; S_CSL=hbar^2*eta", "extracted"),
    ("bound_rule", "hbar^2 eta <= dS_total", "-",     "'provides the estimation of the upper bound of the CSL force as hbar^2 eta <= dS_total'", "extracted"),
    ("omega1/2pi", 12.9,                "Hz",         "'omega_1/2pi ~ 12.9 Hz'", "extracted"),
    ("dof",        "centre of mass",    "-",          "'rho_s(t) ... describing the center of mass motion' (Eq.1); no internal modes", "extracted"),
    ("m_from_R_rho", mass(1.0e-6, 1.1e3), "kg",       "computed (4/3)pi R^3 rho from the two extracted values", "computed"),
]

PUBLISHED_CONTOUR = [   # Table 1, right-hand columns
    (1e-7, 10**-6.4),
    (1e-6, 10**-7.4),
]

R_A, RHO_A = 1.0e-6, 1.1e3
M_STATED = 4.7e-15
SQRT_DS = 3.3e-20
DS_TWO_SIDED = SQRT_DS**2          # the paper's delta-correlated strength


def banner(t):
    print("\n" + t + "\n" + "-" * len(t))


banner("GATE 1 -- extraction ledger (primary source: arXiv:1907.06896)")
for name, val, unit, ref, kind in LEDGER:
    v = f"{val:.4g}" if isinstance(val, float) else str(val)
    print(f"  {name:<14} {v:<12} {unit:<10} [{kind}]  {ref}")

banner("GATE 1 -- resolution of the panel's 10^-6.2 vs 10^-6.4 conflict")
print("  Table 1 of the paper, verbatim: lambda(rC=1e-7 m) = 10^-6.4 s^-1,")
print("                                  lambda(rC=1e-6 m) = 10^-7.4 s^-1,")
print("  both at 95% CL. The 10^-6.2 figure does not appear in the paper.")
print("  RESOLVED: 10^-6.4. The reviewer reporting 10^-6.2 was wrong.")

banner("GATE 1 -- internal consistency of the extracted geometry")
m_geo = mass(R_A, RHO_A)
print(f"  m from (R=1.0 um, rho=1.1e3)  = {m_geo:.3e} kg = {m_geo*1e15:.2f} pg")
print(f"  m as stated in the paper      = {M_STATED:.3e} kg = {M_STATED*1e15:.2f} pg")
print(f"  ratio                          = {M_STATED/m_geo:.4f}  ({100*(M_STATED/m_geo-1):+.1f}%)")
print("  -> R is a RADIUS, not a diameter: a 1.0 um diameter would give 0.58 pg,")
print("     8x below the stated mass. Diagnostic #4 of the plan is cleared.")
print("  -> the residual 2% is the paper's own rounding; both masses are carried")
print("     below so the reproduction does not depend on which is used.")

# --------------------------------------------------------------------- Gate 2
banner("GATE 2 -- convention reconciliation (the whole ballgame)")
print("  Paper : <f f> = S delta(t-s), S_th = 2 m gamma kB T   -> TWO_SIDED")
print("  Code  : S_ff_csl default                              -> ONE_SIDED = 2 x TWO_SIDED")
print(f"  Ceiling as published: sqrt(dS_total) < {SQRT_DS:.1e} N/rtHz")
print(f"    -> dS_total(two-sided) = {DS_TWO_SIDED:.4e} N^2/Hz")
print(f"    -> dS_total(one-sided) = {2*DS_TWO_SIDED:.4e} N^2/Hz")

banner("GATE 2 -- reproduction of the published contour")
print(f"  {'rC [m]':>9} {'published':>12} {'this code':>12} {'log10 lam':>10} "
      f"{'ratio':>8} {'rounds to':>11}  {'verdict':>8}")
rows = []
for rC, lam_pub in PUBLISHED_CONTOUR:
    lam = lambda_exclusion([rC], R_A, RHO_A, DS_TWO_SIDED, convention=TWO_SIDED)[0]
    # same thing computed through the paper's own Eq.(3), with its stated mass
    lam_eq3 = DS_TWO_SIDED / (HBAR**2 * eta_zheng(1.0, rC, R_A, M_STATED))
    ratio = lam / lam_pub
    rounded = round(np.log10(lam), 1)
    ok = np.isclose(rounded, np.log10(lam_pub), atol=1e-9)
    rows.append((rC, lam_pub, lam, lam_eq3, ratio, ok))
    print(f"  {rC:>9.0e} {lam_pub:>12.3e} {lam:>12.3e} {np.log10(lam):>10.4f} "
          f"{ratio:>8.3f} {10**rounded:>11.2e}  {'MATCH' if ok else 'MISS':>8}")

print("\n  Same points recomputed through the paper's Eq.(3) with its stated mass")
print("  (4.7 pg) instead of (R, rho) -- an independent path to the same number:")
for rC, lam_pub, lam, lam_eq3, ratio, ok in rows:
    print(f"  {rC:>9.0e} published {lam_pub:>10.3e}   via Eq.(3) {lam_eq3:>10.3e} "
          f"  log10 {np.log10(lam_eq3):>8.4f}   ratio {lam_eq3/lam_pub:.3f}")

banner("GATE 2 -- shape / slope check")
(r1, p1), (r2, p2) = PUBLISHED_CONTOUR
l1 = lambda_exclusion([r1], R_A, RHO_A, DS_TWO_SIDED, convention=TWO_SIDED)[0]
l2 = lambda_exclusion([r2], R_A, RHO_A, DS_TWO_SIDED, convention=TWO_SIDED)[0]
slope_pub = (np.log10(p2) - np.log10(p1)) / (np.log10(r2) - np.log10(r1))
slope_ours = (np.log10(l2) - np.log10(l1)) / (np.log10(r2) - np.log10(r1))
print(f"  published log-log slope = {slope_pub:+.4f}")
print(f"  this code               = {slope_ours:+.4f}   ({100*abs(slope_ours/slope_pub-1):.1f}% off)")

banner("GATE 2 -- the trap: what happens if the convention is NOT reconciled")
for rC, lam_pub in PUBLISHED_CONTOUR:
    lam_bad = lambda_exclusion([rC], R_A, RHO_A, DS_TWO_SIDED, convention=ONE_SIDED)[0]
    print(f"  rC={rC:.0e}: naive one-sided gives {lam_bad:.3e} "
          f"(log10 {np.log10(lam_bad):+.3f}, rounds to 10^{round(np.log10(lam_bad),1)}) "
          f"vs published 10^{np.log10(lam_pub):.1f}  -> factor {lam_pub/lam_bad:.1f} WRONG")

banner("GATE 2 -- verdict")
allok = all(r[5] for r in rows)
worst = max(abs(r[4] - 1) for r in rows)
print(f"  every tested point matches to the paper's stated precision: {allok}")
print(f"  worst deviation before rounding: {100*worst:.1f}%  (gate is 30%)")
print(f"  SMOKE TEST (factor 2): {'PASS' if worst < 1.0 else 'FAIL'}")
print(f"  VERIFICATION GATE (30%): {'PASS' if worst < 0.30 else 'FAIL'}")

banner("GATE 2 -- what this does and does NOT establish  [READ THIS]")
print("""  Zheng Eq.(3) and csl_core.S_ff_csl are the SAME FUNCTION. Writing
  B(y) = e^-y^2 - 1 + (y^2/2)(e^-y^2 + 1) and K(y) = 1 - 2/y^2 + e^-y^2(1+2/y^2),
  the identity B(y) = (y^2/2) K(y) holds exactly, and with m = (4/3)pi R^3 rho
  the paper's hbar^2*eta equals this module's two-sided S_ff term by term.
  The test suite asserts this to 1e-10 over 0.3 <= y <= 30.

  Consequence: reproducing this contour at 2, 3 or 300 points validates
  TRANSCRIPTION, PARAMETERS and PSD CONVENTION. It does NOT independently
  validate the geometric factor, because the anchor uses the same geometric
  factor. The plan's '>=3-point curve match' cannot buy independence here;
  no number of points from this paper can.

  The geometric factor is instead supported by two things that ARE independent:
    (1) the from-scratch re-derivation in DERIVATION.md, which starts from the
        mass-proportional CSL master equation and never consults Eq.(3); and
    (2) the two asymptotic limits (y^4/6 and 1) checked in test_csl.py.
  Genuine external validation of the geometry requires Gate 3: a different
  geometry (cantilever, layered mass) or a different observable.""")
