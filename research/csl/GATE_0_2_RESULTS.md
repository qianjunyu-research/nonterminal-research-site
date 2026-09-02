# Gate 0-2 execution record

Results of executing `CSL_Verification_Execution_Plan_v2.md`. The plan file is
**not edited** — it is the frozen input, and its SHA is recorded below.
Corrections to statements in the plan are recorded here instead.

**Verdict: Gate 0 PASS, Gate 1 PASS, Gate 2 PASS.** The calculator reproduces
the primary anchor at every published point once the PSD convention is
reconciled. Statement 1 of Gate 7 is available. Proceed to Gate 3.

---

## Frozen artefacts (SHA-256)

```
c3c3347f87a65bb618414f36b521a6ed1058dfeba5471ef7943478519895eac0  CSL_Verification_Execution_Plan_v2.md
abdea39d00748a968e1cc6c54adba9acdd918f7cf9311e8cb3270213cb59d4d2  csl_core.py
fd6acbe451bacde1a1a53dc8d5a700b6647004aae8487c59bb3d2a828f56cfdb  test_csl.py
20425b30d16062eae765bd7dc2a3e0220c5e7adf06d6698865dd376f8f58b54e  anchor_zheng2020.py
c3f9df049067d7caa12f03d2551fc47a70227f692ec412459250cfcfb27a0ab2  verify_derivation.py
4fa6befa8d8a75c74122ba27e6c680ac5b228c509024a9069db990cb8227064d  DERIVATION.md
```

Environment: Python 3, NumPy 2.4.6. All three scripts exit 0.

---

## Gate 0 — formula audit and unit tests

### Item 1: independent re-derivation of `32*pi^2/3` — **DONE**

`DERIVATION.md` derives it from the mass-proportional CSL master equation
without consulting Eq. (3) of the anchor. `verify_derivation.py` then checks
the analytic result against brute-force quadrature of the k-integral.

```
   y=R/rC    S1 quadrature      S1 csl_core    rel diff
     0.10   8.52013211e-50   8.52013211e-50    9.28e-11
     0.30   5.96882621e-47   5.96882621e-47    7.35e-14
     1.00   5.32461664e-44   5.32461664e-44    7.48e-16
     3.00   3.59708102e-42   3.59708102e-42    3.54e-16
    10.00   5.03493701e-41   5.03493701e-41    2.03e-16

worst relative difference: 9.28e-11
DERIVATION VERIFIED: closed form reproduces direct quadrature

single-nucleon Gamma(inf) = 1.0000000000e-08  (should equal lam = 1.0000000000e-08)
  ratio = 1.0000000000
```

**Correction to the plan.** The plan asked why the prefactor shows `pi^2` when
"CSL Gaussian-kernel integrals normally produce `pi^(3/2)`". The `pi^(3/2)`
does appear — twice — and cancels twice: once against the CSL normalisation
`(4 pi rC^2)^(3/2)` (which is fixed by requiring a single nucleon to collapse
at rate `lam`, verified numerically above to 10 digits), and once between the
`sqrt(pi)` of the radial integral and the `1/sqrt(pi)` of the prefactor. The
surviving `pi^2` is `m^2 = ((4/3) pi R^3 rho)^2`. There is nothing exotic in it.

Two error functions also appear in the radial integral and cancel identically,
which is why the closed form contains no `erf`.

### Item 2: PSD convention declared — **DONE**

Declared at the top of `csl_core.py`. `ONE_SIDED` is the module default (it
preserves the frozen checksum); `TWO_SIDED` is the delta-correlated strength
used throughout the collapse-model literature. Every function that returns or
consumes a PSD now takes an explicit `convention` argument and rejects unknown
values. `S1 = 2 * S2` exactly.

### Item 3: unit tests — **DONE**

```
PASS linear in lambda
PASS scales as rho^2
PASS R<<rC -> K=y^4/6  K=1.667e-13
PASS R>>rC -> K->1  K=0.99999800
PASS R<<rC -> S~R^6 (m^2)  ratio=64.000
PASS R>>rC -> S~R^2 (surface)  ratio=4.001
PASS stable at R/rC=1e-03  patched=1.667e-13 naive=0.000e+00
PASS stable at R/rC=1e-04  patched=1.667e-17 naive=0.000e+00
PASS branches agree at switch point  rel_diff=2.59e-08
PASS no warnings / finite over 30 decades of y  K=[0.000e+00 1.667e-93 1.667e-09 1.036e-01 1.000e+00]
PASS checksum S_ff (one-sided)  S_ff=3.5673e-44 N^2/Hz
PASS one-sided = 2 x two-sided
PASS unknown convention rejected
PASS heating rate independent of convention  dE/dt=2.648e-27 W
PASS Zheng Eq.(3) == code (two-sided), 0.3<=y<=30  worst rel_diff=5.73e-14
PASS unpatched form unusable at y=1e-03 (patched is sound)  unpatched/patched=1.913e+02
PASS unpatched form unusable at y=1e-04 (patched is sound)  unpatched/patched=1.293e+08
PASS lambda_exclusion inverts S_ff_csl  lambda=1.000000e-08

GATE 0 PASSED: all checks green
```

---

## Gate 1 — anchor selection and parameter extraction

Primary anchor confirmed as stated in the plan: **Zheng et al., Phys. Rev.
Research 2, 013057 (2020)**, preprint arXiv:1907.06896. Note that Carlesso and
Bassi are co-authors, so the CSL formula in the paper is from the collapse-model
group itself.

All parameters were read from the full text of the preprint. No value in the
ledger comes from a review, summary, or panel report.

**The 10^-6.2 vs 10^-6.4 conflict is RESOLVED: 10^-6.4.** Table 1 of the paper
gives `lambda(rC = 1e-7 m) = 10^-6.4 s^-1` and `lambda(rC = 1e-6 m) =
10^-7.4 s^-1`, both at 95% CL. The figure 10^-6.2 does not appear anywhere in
the paper.

Two further Gate 1 outputs worth recording:

- **`R = 1.0 um` is a radius, not a diameter.** Self-check: a 1.0 um-radius
  sphere at the stated `rho = 1.1e3 kg/m^3` masses 4.61 pg against the paper's
  stated 4.7 pg (2% rounding); a 1.0 um *diameter* would give 0.58 pg, 8x low.
  Plan diagnostic #4 is cleared.
- **The ceiling actually used by the paper is the sigma column**, `sqrt(dS_total)
  < 3.3e-20 N/rtHz`, which the Table 1 caption defines as a standard deviation
  *at 95% confidence level*. The central value is 1.3e-20. Feeding the central
  value instead would give a bound ~6x tighter than published; feeding
  `1.3e-20 + 1.645 sigma` would give one ~1.9x looser. Both are wrong. This is
  recorded as an extracted convention of the paper; its statistical mapping is
  not re-derived here.

Only **two** numeric contour points exist in the paper (Table 1). The plan's
">=3 points" requirement cannot be met from the text, and — see below — more
points would not buy what the plan wanted from them.

---

## Gate 2 — reproduce the primary contour

```

GATE 1 -- extraction ledger (primary source: arXiv:1907.06896)
--------------------------------------------------------------
  geometry       sphere       -          [extracted]  Eq.(2)-(3): mu_s(k)=3m[sin(kR)-kR cos(kR)]/(kR)^3
  material       polyethylene glycol -          [extracted]  Sec. 'The oscillator is a micro-sphere of polyethylene glycol'
  R              1e-06        m          [extracted]  'radius R=1.0 um, corresponding to 4.7 pg'; Fig.1(c) caption
  rho            1100         kg/m^3     [extracted]  'its density is 1.1x10^3 kg/m^3'
  m_stated       4.7e-15      kg         [extracted]  'radius R=1.0 um, corresponding to 4.7 pg (~2.8x10^12 amu)'
  sqrt_dS        3.3e-20      N/rtHz     [extracted]  'We obtain the upper bound sqrt(dS_total) < 3.3e-20 N/sqrt(Hz)'; Table 1 sigma column
  CL             0.95         -          [extracted]  Table 1 caption: 'standard deviations at 95% confidence level'
  psd_conv       two-sided    -          [extracted]  <f_th(t)f_th(s)>=S_th d(t-s) with S_th=2*gamma*m*kB*T_env; S_CSL=hbar^2*eta
  bound_rule     hbar^2 eta <= dS_total -          [extracted]  'provides the estimation of the upper bound of the CSL force as hbar^2 eta <= dS_total'
  omega1/2pi     12.9         Hz         [extracted]  'omega_1/2pi ~ 12.9 Hz'
  dof            centre of mass -          [extracted]  'rho_s(t) ... describing the center of mass motion' (Eq.1); no internal modes
  m_from_R_rho   4.608e-15    kg         [computed]  computed (4/3)pi R^3 rho from the two extracted values

GATE 1 -- resolution of the panel's 10^-6.2 vs 10^-6.4 conflict
---------------------------------------------------------------
  Table 1 of the paper, verbatim: lambda(rC=1e-7 m) = 10^-6.4 s^-1,
                                  lambda(rC=1e-6 m) = 10^-7.4 s^-1,
  both at 95% CL. The 10^-6.2 figure does not appear in the paper.
  RESOLVED: 10^-6.4. The reviewer reporting 10^-6.2 was wrong.

GATE 1 -- internal consistency of the extracted geometry
--------------------------------------------------------
  m from (R=1.0 um, rho=1.1e3)  = 4.608e-15 kg = 4.61 pg
  m as stated in the paper      = 4.700e-15 kg = 4.70 pg
  ratio                          = 1.0200  (+2.0%)
  -> R is a RADIUS, not a diameter: a 1.0 um diameter would give 0.58 pg,
     8x below the stated mass. Diagnostic #4 of the plan is cleared.
  -> the residual 2% is the paper's own rounding; both masses are carried
     below so the reproduction does not depend on which is used.

GATE 2 -- convention reconciliation (the whole ballgame)
--------------------------------------------------------
  Paper : <f f> = S delta(t-s), S_th = 2 m gamma kB T   -> TWO_SIDED
  Code  : S_ff_csl default                              -> ONE_SIDED = 2 x TWO_SIDED
  Ceiling as published: sqrt(dS_total) < 3.3e-20 N/rtHz
    -> dS_total(two-sided) = 1.0890e-39 N^2/Hz
    -> dS_total(one-sided) = 2.1780e-39 N^2/Hz

GATE 2 -- reproduction of the published contour
-----------------------------------------------
     rC [m]    published    this code  log10 lam    ratio   rounds to   verdict
      1e-07    3.981e-07    4.326e-07    -6.3639    1.087    3.98e-07     MATCH
      1e-06    3.981e-08    4.090e-08    -7.3882    1.027    3.98e-08     MATCH

  Same points recomputed through the paper's Eq.(3) with its stated mass
  (4.7 pg) instead of (R, rho) -- an independent path to the same number:
      1e-07 published  3.981e-07   via Eq.(3)  4.157e-07   log10  -6.3812   ratio 1.044
      1e-06 published  3.981e-08   via Eq.(3)  3.931e-08   log10  -7.4055   ratio 0.987

GATE 2 -- shape / slope check
-----------------------------
  published log-log slope = -1.0000
  this code               = -1.0243   (2.4% off)

GATE 2 -- the trap: what happens if the convention is NOT reconciled
--------------------------------------------------------------------
  rC=1e-07: naive one-sided gives 2.163e-07 (log10 -6.665, rounds to 10^-6.7) vs published 10^-6.4  -> factor 1.8 WRONG
  rC=1e-06: naive one-sided gives 2.045e-08 (log10 -7.689, rounds to 10^-7.7) vs published 10^-7.4  -> factor 1.9 WRONG

GATE 2 -- verdict
-----------------
  every tested point matches to the paper's stated precision: True
  worst deviation before rounding: 8.7%  (gate is 30%)
  SMOKE TEST (factor 2): PASS
  VERIFICATION GATE (30%): PASS

GATE 2 -- what this does and does NOT establish  [READ THIS]
------------------------------------------------------------
  Zheng Eq.(3) and csl_core.S_ff_csl are the SAME FUNCTION. Writing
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
  geometry (cantilever, layered mass) or a different observable.
```

### Result

| `rC` [m] | published | this calculator | ratio | rounds to |
|---|---|---|---|---|
| 1e-7 | 10^-6.4 = 3.981e-7 | 4.326e-7 (10^-6.364) | 1.087 | 10^-6.4 ✅ |
| 1e-6 | 10^-7.4 = 3.981e-8 | 4.090e-8 (10^-7.388) | 1.027 | 10^-7.4 ✅ |

Smoke test (factor 2): **PASS**. Verification gate (30%): **PASS**, worst
deviation 8.7%. Log-log slope: -1.024 against a published -1.000, 2.4% off.

The residual is not a discrepancy in any meaningful sense: the paper quotes
`log10(lambda)` to one decimal, and both computed values round to exactly the
published figures. Using the paper's *stated* mass (4.7 pg) in its own Eq. (3)
rather than `(R, rho)` tightens the agreement further, to 4.4% and 1.2%.

### The convention was the whole thing

Comparing the code's declared one-sided PSD directly against the published
`3.3e-20 N/rtHz` — i.e. skipping the reconciliation — gives 10^-6.7 and
10^-7.7. That is a factor 1.8-1.9 error, it would have *failed* the 30% gate,
and it is the single failure mode this exercise was built to catch. Plan
diagnostic #1 is the operative one; #2-#6 are all clean.

---

## Corrections to the plan

1. **Change-log item 6 understates the failure.** The plan says the naive
   geometric form "returns **exactly 0.0** for R/r_C <= 1e-3 — silent failure".
   True in the `K(y)` grouping. But in the anchor's own grouping (Eq. 3), the
   same cancellation returns a **191x overestimate** at `y = 1e-3` and a
   **1.3e8x overestimate** at `y = 1e-4` — not zero. An overestimate is the
   more dangerous failure: zero yields an infinite `lambda` bound that anyone
   would notice, whereas a 191x overestimate yields a plausible-looking bound
   that is 191x too aggressive. `test_csl.py` now asserts the magnitude of the
   blow-up rather than just non-zero-ness.

2. **The "unresolved factor 2" in the heating rate is resolved, not unresolved.**
   The plan records `dE/dt = S_ff/(2m)` vs `S_ff/(4m)` as a genuine literature
   split turning on whether `d<p^2>/dt = Dp` or `2 Dp`. It is the one-sided /
   two-sided choice wearing a different hat: `dE/dt = S2/(2m) = S1/(4m)`, and
   both quoted forms are correct for their own PSD. Confirmed independently by
   the anchor's own thermal relation (`S_th = 2 m gamma kB T_eff`, and
   `2 gamma m kB T_csl = hbar^2 eta`). The function is restored as
   `heating_power_free_1d` with a required convention argument, and the test
   suite asserts both routes agree to machine precision. It is still off the
   critical path — validate in `S_ff` — but it is no longer a known unknown.

3. **A >=3-point contour match cannot do what the plan asks of it — for this
   anchor.** Zheng Eq. (3) and `csl_core.S_ff_csl` are the *same function*:
   with `B(y) = e^-y^2 - 1 + (y^2/2)(e^-y^2 + 1)` and `K(y) = 1 - 2/y^2 +
   e^-y^2 (1 + 2/y^2)`, the identity `B(y) = (y^2/2) K(y)` is exact, and with
   `m = (4/3) pi R^3 rho` the paper's `hbar^2 eta` equals this module's
   two-sided `S_ff` term by term. `test_csl.py` asserts this to 1e-10 across
   `0.3 <= y <= 30` via a second, independent transcription of Eq. (3) written
   in the paper's own variables.

   So reproducing this contour at 2, 3 or 300 points validates transcription,
   parameters and convention — real things, and exactly the things that were
   most likely to be wrong. It does **not** independently validate the geometric
   factor, and no number of points from this paper ever could. The plan's
   change-log item 4 ("a one-point match can occur while the geometry
   dependence is wrong") is sound reasoning that happens not to bind here.

   Independent support for the geometry comes from elsewhere: the from-scratch
   derivation plus quadrature check (Gate 0 item 1), and the two asymptotic
   limits. Genuine external validation needs Gate 3 — a different geometry or
   observable.

4. **Eq. (1) of the anchor is off by 2 against its own Eq. (2).** The paper
   writes `L_CSL[rho] = -eta_i [x_i,[x_i,rho]]` while its Eq. (2) for `eta_i`
   equals `2 Dp / hbar^2` in the standard normalisation; consistency requires
   the coefficient `eta_i / 2`. This affects **no** number in the paper, which
   computes exclusively through `S_CSL = hbar^2 eta` and Eq. (3), both of which
   are correct. Recorded so that anyone re-deriving from Eq. (1) knows why they
   land on a factor 2.

5. **No filename or import defect was present** in the delivered package. Both
   files ran unmodified on first execution. A review reporting `csl_core.py` as
   unimportable was describing its own copy, not the artefact.

---

## Gate 7 statement 1 (available now)

> On Zheng et al., Phys. Rev. Research 2, 013057 (2020) — a 1.0 um-radius
> polyethylene-glycol sphere, `rho = 1.1e3 kg/m^3`, diamagnetically levitated
> at 12.9 Hz, with published residual force noise `sqrt(dS_total) < 3.3e-20
> N/rtHz` at 95% CL in the delta-correlated PSD convention — the calculator
> returns `lambda(rC = 1e-7 m) = 4.33e-7 s^-1` and `lambda(rC = 1e-6 m) =
> 4.09e-8 s^-1`, against published bounds of 10^-6.4 and 10^-7.4 s^-1. Both
> agree to the paper's quoted precision (worst deviation 8.7%, gate 30%); the
> log-log slope agrees to 2.4%. The residual discrepancy is the paper's
> one-decimal rounding of `log10(lambda)`. The reconciliation applied was
> one-sided to two-sided PSD (factor 2); no other adjustment was made, and no
> parameter was tuned.

---

## What is next, and what is not established

Gate 3 is now the binding constraint, and it should be chosen to test the
**geometry**, not the arithmetic: a cantilever or layered-mass experiment whose
form factor is not `3[sin u - u cos u]/u^3`. Reproducing another sphere paper
would re-test what is already established.

Not established by anything above: that the CSL geometric factor is physically
right (only that it is correctly derived from the CSL master equation and
correctly transcribed); anything about gaps in the exclusion map; anything
about colored CSL.
