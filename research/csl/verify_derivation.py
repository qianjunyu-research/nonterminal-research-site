"""Numerical audit of DERIVATION.md.

Evaluates the CSL momentum-diffusion k-integral by direct quadrature, with no
use of the closed form, and compares against csl_core. If the analytic
integration in DERIVATION.md sections 5-6 is wrong, this fails.
"""
import numpy as np
from csl_core import HBAR, M0, S_ff_csl, mass, ONE_SIDED, TWO_SIDED


def form_factor(u):
    """3[sin u - u cos u]/u^3, stable at small u (series: 1 - u^2/10 + u^4/280)."""
    u = np.asarray(u, dtype=float)
    small = u < 1e-3
    us = np.where(small, 1.0, u)
    big = 3.0 * (np.sin(us) - us * np.cos(us)) / us**3
    ser = 1.0 - u**2 / 10.0 + u**4 / 280.0
    return np.where(small, ser, big)


def Dp_quadrature(lam, rC, R, rho, n=4_000_00):
    """Dp = (hbar^2 lam (4 pi rC^2)^(3/2) / (2 m0^2)) (1/(6 pi^2)) Int dk k^4 e^{-k^2 rC^2} |mu|^2

    Integral truncated where BOTH the Gaussian (width 1/rC) and the form factor
    envelope (~1/(kR)^2) have died: k_max = 12/rC plus many sphere oscillations.
    """
    m = mass(R, rho)
    k_max = 12.0 / rC
    k = np.linspace(k_max / n, k_max, n)
    integrand = k**4 * np.exp(-(k * rC) ** 2) * (m * form_factor(k * R)) ** 2
    integral = np.trapezoid(integrand, k)
    pref = HBAR**2 * lam * (4 * np.pi * rC**2) ** 1.5 / (2 * M0**2)
    return pref * integral / (6 * np.pi**2)


print(f"{'y=R/rC':>9} {'S1 quadrature':>16} {'S1 csl_core':>16} {'rel diff':>11}")
worst = 0.0
for y in [0.1, 0.3, 1.0, 3.0, 10.0]:
    rC, rho, lam = 1e-7, 1.1e3, 1e-8
    R = y * rC
    s_quad = 4.0 * Dp_quadrature(lam, rC, R, rho)          # S1 = 4 Dp
    s_code = S_ff_csl(lam, rC, R, rho, convention=ONE_SIDED)
    d = abs(s_quad - s_code) / s_code
    worst = max(worst, d)
    print(f"{y:>9.2f} {s_quad:>16.8e} {s_code:>16.8e} {d:>11.2e}")

print()
ok = worst < 2e-5
print(f"worst relative difference: {worst:.2e}")
print("DERIVATION VERIFIED: closed form reproduces direct quadrature"
      if ok else "DERIVATION FAILED")

# Single-nucleon normalisation check (DERIVATION.md section 3).
lam = 1e-8
rC = 1e-7
n = 2_000_000
k = np.linspace(1e-9 / rC, 20.0 / rC, n)
# Gamma(inf) = lam (4 pi rC^2)^{3/2} Int d^3k/(2pi)^3 e^{-k^2 rC^2}
integral = np.trapezoid(4 * np.pi * k**2 * np.exp(-(k * rC) ** 2), k) / (2 * np.pi) ** 3
gamma_inf = lam * (4 * np.pi * rC**2) ** 1.5 * integral
print(f"\nsingle-nucleon Gamma(inf) = {gamma_inf:.10e}  (should equal lam = {lam:.10e})")
print(f"  ratio = {gamma_inf/lam:.10f}")

raise SystemExit(0 if ok and abs(gamma_inf / lam - 1) < 1e-6 else 1)
