# CSL Exclusion-Map Verification — Execution Plan v2
*Self-contained handoff. Supersedes v1. Revised after five-reviewer adversarial panel.*

---

## Change log from v1

| # | Change | Reason |
|---|---|---|
| 1 | Primary verification anchor moved from Hempston 2017 to a dedicated CSL-test paper | Hempston's λ≈10⁻⁶ is a *projected* limit from a ΔT estimate, not a measured exclusion contour |
| 2 | Verification observable changed from heating rate to **S_ff** | Removes the unresolved D_p convention from the critical path |
| 3 | Tolerance tightened: factor-2 smoke test, then ≤30% or stated experimental uncertainty | "within an order of magnitude" hides ×2, ×2π, ASD/PSD, radius/diameter, and density errors simultaneously |
| 4 | Single-point match replaced by ≥3-point curve match | A one-point match can occur while the geometry dependence is wrong |
| 5 | Density made a required input | S_ff ∝ ρ²; 2200 vs 2650 kg/m³ is a 1.45× error |
| 6 | Series branch added to geometric factor | Naive form returns **exactly 0.0** for R/r_C ≤ 10⁻³ — silent failure inside the large-r_C search region |
| 7 | Gate 0 (formula + unit tests) added before any literature contact | Nothing downstream is meaningful if the geometry is wrong |
| 8 | Gap claim split into *instrument-class* vs *global*, with white/colored CSL stated as an assumption | The regions v1 targeted are already closed under white CSL |
| 9 | Framing overstatements corrected | See "Framing" below |

---

## What this is

**Continuous Spontaneous Localization (CSL)** is an objective-collapse model — a proposed modification of quantum mechanics in which wavefunction collapse is a fundamental stochastic physical process rather than hidden unitary evolution plus decoherence. It is **one of several** quantitatively testable collapse models (GRW, Diósi–Penrose, dissipative CSL, colored CSL), and it is the most developed of the family that would permit genuine destruction rather than relocation of quantum correlation. Standard QM forbids destruction: any linear, completely positive channel admits a Stinespring dilation, so some larger system always holds what disappeared.

CSL has two free parameters:
- **λ** — collapse rate (s⁻¹)
- **r_C** — correlation length (m)

Testing works by **exclusion only**. CSL predicts a universal stochastic force acting on every massive object, producing anomalous heating *beyond* modeled channels (gas damping, photon recoil, blackbody, patch potentials, feedback backaction). Standard QM predicts no such residual — not zero total heating. Any (λ, r_C) pair predicting more than the measured *unexplained residual* is ruled out. A null result can never confirm CSL; the map only shrinks.

## The goal

**Verify the calculator reproduces a published exclusion contour, then state what sensitivity would advance a chosen boundary.**

Not "find a gap." The realistic outcome is that no white-CSL gap exists in the regions a sphere-heating calculator can reach. That outcome is a **pass**, not a failure, and the deliverable is written so it does not depend on a gap existing.

---

## Gate 0 — Formula audit and unit tests
*No literature contact. Must pass before Gate 1.*

- [ ] **Independently re-derive** the numerical prefactor 32π²/3 from the CSL diffusion constant η. Do not confirm it from this file. CSL Gaussian-kernel integrals normally produce π^{3/2}; the π² here needs a derivation, not a citation.
- [ ] Declare the PSD convention in writing (one-sided vs two-sided) before touching data.
- [ ] Run `test_csl.py`. All must pass:

| Test | Expected | Status |
|---|---|---|
| Linear in λ | exact | ✅ verified |
| Scales as ρ² | exact | ✅ verified |
| R ≪ r_C → K → y⁴/6 | coherent limit | ✅ verified |
| R ≫ r_C → K → 1 | surface limit | ✅ verified |
| R ≪ r_C → S_ff ∝ R⁶ ∝ m² | N² coherent scaling | ✅ ratio 64.000 |
| R ≫ r_C → S_ff ∝ R² | surface-dominated | ✅ ratio 4.001 |
| Stable at R/r_C = 10⁻³, 10⁻⁴ | nonzero | ✅ naive gives 0.0, patched gives 1.667e-13 / 1.667e-17 |
| Transcription checksum | S_ff = 3.567×10⁻⁴⁴ N²/Hz | ✅ (checksum only — proves nothing physical) |

**The asymptotic tests are the real formula check available without literature.** Both limits are correct, so the functional form is almost certainly right. The prefactor remains unverified.

---

## Gate 1 — Anchor selection and parameter extraction

**Primary anchor:** Zheng et al., *Phys. Rev. Research* **2**, 013057 (2020) — magnetogravitational microsphere, dedicated CSL test, publishes a residual force-noise number, a stated confidence level, and a drawn (λ, r_C) contour from the same formula family.

⚠️ **The panel disagreed on Zheng's quoted bound**: one reviewer reported λ < 10⁻⁶·² s⁻¹ at r_C = 10⁻⁷ m, another λ < 10⁻⁶·⁴. **Resolve from the paper.** Do not average, do not pick the convenient one. Which is correct is itself a Gate 1 output.

Extract, explicitly, and record each with a page/equation reference:
- particle radius R (m) and density ρ (kg/m³) — *as the paper states them, not as silica defaults*
- residual/excess force-noise ceiling √S_ff (N/√Hz) **and the paper's PSD convention**
- confidence level and integration time
- at least **3 points** along the published λ(r_C) contour, for multi-point comparison
- whether the contour is CM or includes internal modes

**Secondary anchor:** a Vinante-group cantilever paper that writes the one-sided factor of 2 explicitly in the text. Use it to lock the convention, not to validate geometry (a sphere-only calculator will not reproduce a cantilever contour; that is expected, not a finding).

**Demoted to tertiary:** Hempston, Vovroš, Toroš, Rashid, Ulbricht, *Appl. Phys. Lett.* **111**, 133111 (2017) / arXiv:1706.09774. This is the real source of the v1 target sentence: *"the minimum value of λ that could be excluded by the current experimental setup is ≈10⁻⁶ s⁻¹ (achieved at r_C ≈ 0.3×10⁻⁷ m)."* Note the modal verb. Their parameters: silica ρ = 2650 kg/m³, R = 41±6 nm (DC) / 50±6 nm (AC), T_cm ~ 3 K, 1.6×10⁻⁵ mbar, force 3.0±1.5 ×10⁻²⁰ N in 10 s, thermal limit ~3.2×10⁻²⁰ N/√Hz. They published **no** exclusion contour from a measured residual floor — they estimated ΔT_CSL(λ, r_C) ≳ ΔT with no ΔT, no averaging time, and no S_ff convention stated.

Two reviewers independently computed that at their claimed point the CSL force noise is ~1.6×10⁻²¹ N/√Hz, roughly 20× *below* their quoted force sensitivity — i.e. reconstructing their number from √S_ff gives λ ~ 10⁻⁴, two to three orders off. **That is not a code bug and must not be patched away.** It is the difference between a resonant force measurement and a residual heating-rate floor. Matching Hempston's sentence to within an order of magnitude would be nearly automatic and would validate nothing.

---

## Gate 2 — Reproduce the primary contour

Run the calculator with Gate 1 parameters at ≥3 r_C values. Compare **√S_ff to √S_ff**, never heating rate to heating rate.

- **Smoke test:** within factor 2 before convention reconciliation.
- **Verification gate:** after reconciling conventions, within **30%** or the paper's stated experimental uncertainty, whichever is larger, **at every tested point**.
- **Shape check:** the log-log slope between points must match, not just the values. A one-point match with wrong slope means the geometric factor is wrong.

**If it fails, that failure is the result. Stop and report it.** Do not tune the factor of 2 to make the anchor match. Diagnose in this order:
1. one-sided vs two-sided PSD (×2)
2. ASD vs PSD (squaring)
3. density taken as a default rather than the paper's value (up to ×1.45)
4. radius vs diameter (×2 in R, ×4 in S_ff at large R)
5. total measured noise vs unexplained residual (this is the one v1 got structurally wrong)
6. CM vs internal modes

---

## Gate 3 — Independent second reproduction

Reproduce a second experiment using a **different observable or convention**. Confidence comes from two independent reproductions, not one. Hempston's ΔT route is acceptable here *only if* the ΔT statistic can be recovered; if it cannot, record that as unrecoverable and use a different paper.

---

## Gate 4 — Map assembly

Overlay published contours from all modalities that constrain the same plane:
- levitated / optomechanical spheres
- cantilevers (Vinante 2016/2017, multilayer follow-ups)
- LISA Pathfinder — translational **and** the rotational update
- spontaneous X-ray emission (verify the current strongest: reviewers cited both IGEX and a XENONnT 2025 bound of λ/r_C² < 3.8×10⁻³ s⁻¹m⁻² at 90% CL — **confirm from primary source before use**)
- cold atoms / matter-wave interferometry
- gravitational-wave detectors
- astrophysical heating (neutron star, white dwarf) — flag as model-dependent

Mark GRW (λ=10⁻¹⁶, r_C=10⁻⁷) and the Adler **band** (λ ~ 10⁻⁸±² at r_C = 10⁻⁷) as landmarks. Adler is a band, not a point. Remove all placeholder particles (R = 71.5 nm, floors 10⁻²⁹/10⁻³¹ J/s) from any figure shown as a result.

---

## Gate 5 — Candidate region search

The sphere geometric factor is weakest exactly where v1 hoped to find gaps:
- r_C ≪ R: S_ff ∝ λ r_C² R² — λ-sensitivity collapses as r_C²
- r_C ≫ R: correlated whole-body noise — CM sensitivity drops as R⁶/r_C²

Optimize (R, ρ, S_ff floor) against regions that survive Gate 4, and state the required floor explicitly.

---

## Gate 6 — Global prior-art survival gate
**Mandatory. Not skippable because Gate 5 produced something exciting.**

A region is only called uncovered if it survives comparison against every modality in Gate 4 **plus** a fresh search for papers newer than the overlay.

Distinguish, in writing, two different claims:
- **instrument-class gap** — "not covered by levitated-particle heating experiments"
- **global gap** — "not excluded by any credible existing modality"

v1 conflated these. A gap at r_C < 10⁻⁸ m is an instrument-class gap only. Under **white** CSL it is closed by X-ray emission bounds. It reopens **only if** CSL noise is colored with a high-frequency cutoff below the X-ray channel — and that cutoff is an assumption you are importing, not a discovery you are making. It must appear in the same sentence as the claim.

---

## Gate 7 — Deliverable

Two statements, in order, neither requiring a gap to exist:

1. **Anchor statement.** "On experiment E, with published residual S_ff ≤ S★ and geometry G, the calculator returns λ(r_C) within factor k of the published contour at N points. The residual discrepancy is identified as [convention / density / observable]."

2. **Conditional sensitivity statement.** "Under white CSL, region Y is already closed by [modality]. Under colored CSL with cutoff Ω_c, a system with {R, ρ, S_ff floor} would advance the boundary over Y by factor F. The cutoff is an assumption, not a result."

If statement 1 fails, stop. That failure is the deliverable.

---

## Working code

`csl_core.py` — verified to pass all Gate 0 tests.

```python
"""CSL sphere force-noise calculator. Primary observable is S_ff (N^2/Hz).
Conventions are declared explicitly and NOT used in the verification path."""
import numpy as np

HBAR = 1.054571817e-34
M0   = 1.66053906660e-27   # nucleon reference mass (amu)

def geometric_factor(R, rC):
    """K(y), y = R/rC. Series branch below y=0.05 to avoid catastrophic cancellation.
    Naive form returns exactly 0.0 for y <~ 1e-3."""
    y = np.asarray(R/rC, dtype=float)
    small = y < 5e-2
    naive  = 1 - 2/y**2 + np.exp(-y**2)*(1 + 2/y**2)
    series = y**4/6 - y**6/12 + y**8/40 - y**10/180
    return np.where(small, series, naive)

def S_ff_csl(lam, rC, R, rho):
    """One-sided CSL force-noise PSD, homogeneous sphere. rho is REQUIRED (S_ff ~ rho^2)."""
    return (32*np.pi**2*HBAR**2*lam*rC**2*rho**2*R**2/(3*M0**2)) * geometric_factor(R, rC)

def mass(R, rho):
    return rho*(4/3)*np.pi*R**3

# --- Conversions. NOT on the verification path. Each declares its convention. ---
def Dp_from_Sff(S_ff, convention="Dp=S/2"):
    if convention == "Dp=S/2": return S_ff/2     # d<p^2>/dt = 2*Dp
    if convention == "Dp=S/4": return S_ff/4     # d<p^2>/dt = Dp
    raise ValueError(convention)

def energy_rate_free_1d(S_ff, m, convention="Dp=S/2"):
    """UNRESOLVED x2: literature splits on the Dp definition. Do not use to validate."""
    return Dp_from_Sff(S_ff, convention)/m

def lambda_exclusion(rC_array, R, rho, S_ff_ceiling):
    """lambda(rC) at which predicted S_ff equals the published residual force-noise ceiling.
    S_ff is linear in lambda, so this is exact."""
    return np.array([S_ff_ceiling/S_ff_csl(1.0, rC, R, rho) for rC in rC_array])
```

### On the removed heating-rate function

v1 used dE/dt = S_ff/(2m). One reviewer argued for S_ff/(4m) via the one-sided thermal relation S_F = 4mγk_BT ⟹ ΔT = S_F/(4mγk_B) ⟹ P = γk_BΔT = S_F/(4m). **The ×2 is genuinely unresolved** — it turns on whether d⟨p²⟩/dt = D_p or 2D_p, and both conventions appear in the literature.

This is not resolved here. It is *removed from the critical path*: validate in S_ff, which is what papers publish. Both conventions are retained as explicitly labeled, non-default options. If a heating rate is ever needed, the convention must be locked against a paper that writes the factor in its text.

---

## Frozen spec

Before execution, freeze: this file's SHA, `csl_core.py`, `test_csl.py`, the Gate 0 test output, and the Gate 1 extraction table with page references for every number. Every numeric claim in the final write-up traces to a ledger row: source, page/equation, value, and whether it was extracted or computed.

**Nothing in the panel review is a source.** Every citation, parameter, and bound quoted in this plan came from AI reviewers and is unverified. The Zheng bound conflict (10⁻⁶·² vs 10⁻⁶·⁴) and the XENONnT figure are the two most likely to be wrong.

---

## Honest scope

**Is:** verifying a calculator against published work, then stating a sensitivity requirement. Modest, checkable, real.

**Is not:** new physics. The physical experiment needs levitated-nanoparticle or optomechanical hardware at quantum-limited sensitivity, cryogenics, and specialized AMO training — a few dozen labs worldwide.

**Standing discipline:** check whether something exists before claiming it doesn't. Five prior claims in this portfolio had prior art found only after someone insisted on checking past the first answer. The v1 verification anchor was case six — the target sentence existed, but not as a calibrated exclusion contour. **Apply the rule to the verification target itself, not only to the result.**

**Panel hygiene note:** one reviewer in the v1 panel reported the code's own placeholder values (R = 71.5 nm, ρ = 2200) back as "extracted source literature parameters," declared verification passed, and produced a gap deliverable on that basis. Any reviewer output whose "extracted" parameters coincide with this file's placeholders is contaminated and must be discarded.
