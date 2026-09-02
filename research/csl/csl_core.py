"""CSL sphere force-noise calculator.

Primary observable: the centre-of-mass force-noise power spectral density S_ff
of a homogeneous sphere under mass-proportional Continuous Spontaneous
Localization with white noise.

=============================================================================
PSD CONVENTION -- declared once, here, and carried explicitly everywhere.
=============================================================================
Two conventions appear in the CSL literature and they differ by exactly 2.

  TWO_SIDED   S2 is the delta-correlated noise strength:
                  <F(t)F(s)> = S2 * delta(t-s)
              equivalently S2 = int dtau exp(i w tau) <F(0)F(tau)>.
              Thermal reference: S2_th = 2*m*gamma*kB*T.
              This is the convention of Zheng et al. PRResearch 2, 013057
              (2020) and of the Bassi/Carlesso collapse-model literature,
              where S_CSL = hbar^2 * eta.

  ONE_SIDED   S1 = 2*S2, the positive-frequency-only PSD.
              Thermal reference: S1_th = 4*m*gamma*kB*T.
              This is the convention that force-sensing/optomechanics papers
              usually mean by "N/sqrt(Hz)".

Both are exposed. Neither is silent: every function that returns or consumes a
PSD takes an explicit `convention` argument, and the module default
(DEFAULT_CONVENTION = ONE_SIDED) exists only for backward compatibility with
the frozen Gate 0 checksum. FOR COMPARISON AGAINST PUBLISHED COLLAPSE-MODEL
BOUNDS, PASS convention=TWO_SIDED.

Derivation of the 32*pi^2/3 prefactor (one-sided): see DERIVATION.md. It is an
independent re-derivation from the mass-proportional CSL master equation, not
a transcription. Result, with y = R/rC:

    D_p  = (8 pi^2/3) hbar^2 lam rC^2 rho^2 R^2 K(y) / m0^2   [dp/dt coeff]
    S2   = 2 D_p = (16 pi^2/3) ...    (delta-correlated strength)
    S1   = 4 D_p = (32 pi^2/3) ...    (one-sided PSD)

and S2 is algebraically identical to hbar^2 * eta of Zheng et al. Eq. (3).
"""
import numpy as np

HBAR = 1.054571817e-34          # J s          (CODATA)
M0   = 1.66053906660e-27        # kg           CSL reference mass = 1 amu
KB   = 1.380649e-23             # J/K

ONE_SIDED = "one-sided"
TWO_SIDED = "two-sided"
DEFAULT_CONVENTION = ONE_SIDED

#: Below this y = R/rC the closed form loses all significance to cancellation.
Y_SERIES_SWITCH = 5e-2


def _convention_factor(convention):
    """Multiplier applied to the delta-correlated strength S2."""
    if convention == TWO_SIDED:
        return 1.0
    if convention == ONE_SIDED:
        return 2.0
    raise ValueError(
        f"unknown PSD convention {convention!r}; use ONE_SIDED or TWO_SIDED"
    )


def geometric_factor(R, rC):
    """K(y), y = R/rC, for a homogeneous sphere.

        K(y) = 1 - 2/y^2 + exp(-y^2) (1 + 2/y^2)

    Limits: K -> y^4/6 as y -> 0 (coherent, S_ff ~ m^2 ~ R^6)
            K -> 1     as y -> inf (surface-dominated, S_ff ~ R^2)

    The closed form suffers catastrophic cancellation for small y: the two
    leading terms are O(1/y^2) while the result is O(y^4), so all significance
    is lost by y ~ 1e-3 (the naive form returns exactly 0.0). A Taylor branch
    is used below Y_SERIES_SWITCH. Both branches are evaluated on guarded
    arguments so neither can raise or emit a warning on the other's domain.
    """
    y = np.abs(np.asarray(R, dtype=float) / np.asarray(rC, dtype=float))
    small = y < Y_SERIES_SWITCH

    y_big = np.where(small, 1.0, y)     # placeholder keeps 1/y^2 finite
    y_sml = np.where(small, y, 0.0)     # placeholder keeps y^10 from overflow

    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        closed = 1.0 - 2.0 / y_big**2 + np.exp(-y_big**2) * (1.0 + 2.0 / y_big**2)
    series = (y_sml**4 / 6.0 - y_sml**6 / 12.0
              + y_sml**8 / 40.0 - y_sml**10 / 180.0)

    out = np.where(small, series, closed)
    return out if out.ndim else out[()]


def mass(R, rho):
    """Mass of a homogeneous sphere."""
    return rho * (4.0 / 3.0) * np.pi * R**3


def S_ff_csl(lam, rC, R, rho, convention=DEFAULT_CONVENTION):
    """CSL force-noise PSD of a homogeneous sphere, in N^2/Hz.

    rho is REQUIRED: S_ff scales as rho^2, so a defaulted density is a
    silent factor-(rho_true/rho_assumed)^2 error.

    convention: ONE_SIDED (default, = 32 pi^2/3 prefactor) or TWO_SIDED
                (= 16 pi^2/3, the delta-correlated strength used by the
                collapse-model literature).
    """
    s2 = (16.0 * np.pi**2 * HBAR**2 * lam * rC**2 * rho**2 * R**2
          / (3.0 * M0**2)) * geometric_factor(R, rC)
    return _convention_factor(convention) * s2


def eta_zheng(lam, rC, R, m):
    """CSL diffusion constant eta, transcribed literally from

        Zheng et al., Phys. Rev. Research 2, 013057 (2020), Eq. (3)

        eta = 6 rC^4 lam m^2 / (m0^2 R^6)
              * [ exp(-R^2/rC^2) - 1 + R^2/(2 rC^2) (exp(-R^2/rC^2) + 1) ]

    Kept as a SECOND, INDEPENDENT implementation written in the paper's own
    variables (m, not rho) so that agreement with S_ff_csl is a real
    transcription test rather than a restatement. The paper's force spectral
    density is S_CSL = hbar^2 * eta, delta-correlated => TWO_SIDED.

    NOTE: this form is numerically unusable for R << rC for the same
    cancellation reason as the closed form of K(y); it is not patched, on
    purpose, so the test suite can show where it dies.
    """
    y2 = (np.asarray(R, dtype=float) / np.asarray(rC, dtype=float))**2
    e = np.exp(-y2)
    return (6.0 * rC**4 * lam * m**2 / (M0**2 * R**6)) * (e - 1.0 + 0.5 * y2 * (e + 1.0))


def S_ff_from_eta(eta, convention=TWO_SIDED):
    """Convert a CSL diffusion constant eta to a force PSD. hbar^2*eta is the
    delta-correlated strength (TWO_SIDED) by definition."""
    return _convention_factor(convention) * HBAR**2 * eta


def heating_power_free_1d(S_ff, m, convention=DEFAULT_CONVENTION):
    """Kinetic-energy growth rate along one axis, in W.

    NOT an open convention question -- it is fixed once the PSD convention is:

        d<p^2>/dt = S2                     (delta-correlated strength)
        dE/dt     = S2/(2m) = S1/(4m)

    Cross-check against the anchor paper's own thermal relation: for a damped
    oscillator, balancing S2/(2m) against gamma*kB*T_eff gives
    S2 = 2*m*gamma*kB*T_eff, which is exactly Zheng et al.'s S_th and their
    2*gamma*m*kB*T_csl = hbar^2*eta. The "unresolved factor 2" recorded in the
    v2 plan was the one-sided/two-sided choice in disguise, not a physics
    ambiguity.
    """
    return S_ff / (2.0 * m * _convention_factor(convention))


def lambda_exclusion(rC_array, R, rho, S_ff_ceiling, convention=DEFAULT_CONVENTION):
    """lambda(rC) at which the predicted S_ff equals a measured residual
    force-noise ceiling. Exact, because S_ff is linear in lambda.

    S_ff_ceiling MUST be expressed in `convention`. Getting this wrong is a
    factor-2 error in lambda and is the single most likely way to mis-reproduce
    a published contour.
    """
    rC = np.asarray(rC_array, dtype=float)
    return np.asarray(S_ff_ceiling) / S_ff_csl(1.0, rC, R, rho, convention=convention)
