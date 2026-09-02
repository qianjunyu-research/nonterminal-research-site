# Independent derivation of the CSL sphere force-noise prefactor

Gate 0 item 1 of the execution plan requires the numerical prefactor `32*pi^2/3`
to be re-derived from the CSL master equation rather than confirmed from the
code or cited from a paper. This document does that. It never uses Eq. (3) of
Zheng et al.; the agreement with that equation, established afterwards in
`anchor_zheng2020.py`, is therefore a genuine check and not a circular one.

The plan noted that "CSL Gaussian-kernel integrals normally produce
`pi^(3/2)`; the `pi^2` here needs a derivation." The resolution is below and
is mundane: the `pi^(3/2)` **does** appear, and it cancels. The surviving
`pi^2` comes from the sphere volume squared, `m^2 = (4/3 pi R^3 rho)^2`.

---

## 1. Starting point

Mass-proportional CSL, in Lindblad form:

```
dp/dt = -(i/hbar)[H, p]
        + (lam (4 pi rC^2)^(3/2) / m0^2)  Int d^3y [ M(y) p M(y) - 1/2 {M(y)^2, p} ]
```

with the smeared mass-density operator

```
M(y) = Sum_j m_j g(y - x_j),      g(x) = (2 pi rC^2)^(-3/2) exp(-x^2 / (2 rC^2))
```

**Normalisation check (not assumed -- verified in step 3):** with this
prefactor a single nucleon of mass `m0` decoheres between well-separated
positions at rate exactly `lam`. That is the definition of `lam`, and it is
what fixes the otherwise arbitrary `(4 pi rC^2)^(3/2)`.

## 2. Fourier form

Write `M~(k) = Int d^3y e^(ik.y) M(y)`. For a rigid body of fixed orientation
with centre of mass `X`,

```
M~(k) = exp(-k^2 rC^2 / 2) exp(i k.X) mu(k),     mu(k) = Int d^3r rho_m(r) e^(ik.r)
```

By Parseval, `Int d^3y M(y) p M(y) = Int d^3k/(2pi)^3 M~(k) p M~(k)^dag`, and
`M~^dag M~ = exp(-k^2 rC^2) |mu(k)|^2` is a c-number. So in the centre-of-mass
position basis the dissipator is purely a decoherence factor:

```
<X| dp/dt |X'> = -Gamma(d) <X| p |X'>,      d = X - X'

Gamma(d) = (lam (4 pi rC^2)^(3/2) / m0^2) Int d^3k/(2pi)^3
                exp(-k^2 rC^2) |mu(k)|^2 [1 - e^(ik.d)]
```

## 3. Normalisation check

For a point nucleon, `mu(k) = m0`, so

```
Gamma(d) = lam (4 pi rC^2)^(3/2) Int d^3k/(2pi)^3 exp(-k^2 rC^2) [1 - e^(ik.d)]
```

Using `Int d^3k/(2pi)^3 exp(-k^2 rC^2) = 1 / (8 pi^(3/2) rC^3)` and
`(4 pi rC^2)^(3/2) = 8 pi^(3/2) rC^3`, the two factors cancel exactly and
`Gamma(inf) = lam`. The normalisation is correct. **This is where the
`pi^(3/2)` goes.**

## 4. Momentum diffusion

Expand for small `d`. The linear term vanishes because `|mu(k)|^2` is even, so

```
Gamma(d) ~= (1/2) Sum_ij d_i d_j C_ij,
C_ij = (lam (4 pi rC^2)^(3/2) / m0^2) Int d^3k/(2pi)^3 exp(-k^2 rC^2) |mu|^2 k_i k_j
```

Matching against `dp/dt = -(Dp/hbar^2)[x,[x,p]]`, whose position-basis form is
`-(Dp/hbar^2) d^2`, gives

```
Dp / hbar^2 = C_zz / 2
```

and, since `[[p^2, x], x] = -2 hbar^2`,

```
d<p^2>/dt = 2 Dp = hbar^2 C_zz
```

## 5. The sphere integral

For a homogeneous sphere, `mu(k) = m * 3[sin(kR) - kR cos(kR)]/(kR)^3`.
Angular average: `Int dOmega k_z^2 = (4 pi/3) k^2`, so
`Int d^3k/(2pi)^3 f(k) k_z^2 = (1/(6 pi^2)) Int_0^inf dk k^4 f(k)`.

Collecting, with `(4 pi rC^2)^(3/2) = 8 pi^(3/2) rC^3`:

```
Dp = (2 hbar^2 lam rC^3 / (3 sqrt(pi) m0^2)) * 9 m^2 * (1/R^5) * I(y),   y = R/rC

I(y) = Int_0^inf du exp(-u^2/y^2) [sin u - u cos u]^2 / u^2
```

Evaluate `I` in closed form. Using
`[sin u - u cos u]^2 / u^2 = (1-cos 2u)/(2u^2) - sin(2u)/u + (1+cos 2u)/2`
and, with `a = 1/y^2`,

```
Int_0^inf e^(-au^2) (1-cos 2u)/(2u^2) du = (pi/2) erf(1/sqrt a) + (sqrt(pi a)/2)(e^(-1/a) - 1)
Int_0^inf e^(-au^2) sin(2u)/u du         = (pi/2) erf(1/sqrt a)
Int_0^inf e^(-au^2) (1+cos 2u)/2 du      = (1/4) sqrt(pi/a) (1 + e^(-1/a))
```

The two `erf` terms cancel identically -- **no error function survives** --
leaving

```
I(y) = (sqrt(pi) y / 4) [ 1 - 2/y^2 + e^(-y^2) (1 + 2/y^2) ]
     = (sqrt(pi) y / 4) K(y)
```

which is exactly `geometric_factor` in `csl_core.py`. The `sqrt(pi)` here
cancels the `1/sqrt(pi)` from step 5, so no half-integer power of `pi` remains.

## 6. Result

```
Dp = (3/2) hbar^2 lam rC^2 m^2 K(y) / (m0^2 R^4)
```

and substituting `m = (4/3) pi R^3 rho`, i.e. `m^2 = (16/9) pi^2 R^6 rho^2`
(**this, and only this, is the source of the pi^2**):

```
Dp = (8 pi^2 / 3) hbar^2 lam rC^2 rho^2 R^2 K(y) / m0^2
```

Therefore

| quantity | definition | prefactor |
|---|---|---|
| `Dp` | coefficient in `-(Dp/hbar^2)[x,[x,p]]` | `8 pi^2/3` |
| `S2` | delta-correlated strength, `<F(t)F(s)> = S2 delta(t-s)`; `= d<p^2>/dt` | `16 pi^2/3` |
| `S1` | one-sided PSD, `= 2 S2` | **`32 pi^2/3`** |

**The code's `32 pi^2/3` is correct for the one-sided PSD it declares.**
Two of the four factors between `Dp` and `S1` are `d<p^2>/dt = 2 Dp`; the other
is the one-sided/two-sided doubling.

## 7. Asymptotics (independent of everything above)

`K(y) = y^4/6 - y^6/12 + y^8/40 - y^10/180 + ...` as `y -> 0`, so
`S_ff ~ R^6 ~ m^2`: whole-body coherent response. `K(y) -> 1` as `y -> inf`,
so `S_ff ~ rC^2 R^2`: surface-dominated. Both are checked in `test_csl.py`.

## 8. Convention declaration (Gate 0 item 2)

`csl_core` declares **one-sided** as its default and exposes **two-sided**
explicitly. The collapse-model literature -- Zheng et al. included -- publishes
in the two-sided (delta-correlated) convention: `S_th = 2 m gamma kB T`,
`S_CSL = hbar^2 eta`. Comparisons against published bounds must pass
`convention=TWO_SIDED`. Failing to do so shifts `lambda` by exactly 2.

## 9. Corollary: the "unresolved factor 2" in the heating rate is resolved

The plan records `dE/dt = S_ff/(2m)` vs `S_ff/(4m)` as a genuine literature
split. It is not. From step 4, `d<p^2>/dt = S2`, hence

```
dE/dt = S2 / (2m) = S1 / (4m)
```

Both quoted forms are correct; they simply name different PSDs. Independent
confirmation from the anchor itself: balancing `S2/(2m)` against `gamma kB T`
for a damped oscillator gives `S2 = 2 m gamma kB T_eff`, which is verbatim
Zheng et al.'s `S_th`, and their `2 gamma m kB T_csl = hbar^2 eta`. The
function is restored in `csl_core` as `heating_power_free_1d` with a required
convention, and `test_csl.py` asserts the two routes agree.
