# CSL exclusion-map verification

Calculator and verification record for Continuous Spontaneous Localization
force-noise bounds on levitated spheres.

| file | role |
|---|---|
| `CSL_Verification_Execution_Plan_v2.md` | frozen spec — **do not edit**; corrections go in the results record |
| `csl_core.py` | the calculator |
| `test_csl.py` | Gate 0 unit tests; exits nonzero on any failure |
| `DERIVATION.md` | independent derivation of the `32*pi^2/3` prefactor (Gate 0 item 1) |
| `verify_derivation.py` | checks that derivation against brute-force quadrature |
| `anchor_zheng2020.py` | Gate 1 extraction ledger + Gate 2 contour reproduction |
| `GATE_0_2_RESULTS.md` | execution record, SHAs, verdicts, corrections to the plan |

## Run

```
pip install numpy
python3 test_csl.py          # Gate 0
python3 verify_derivation.py # derivation audit
python3 anchor_zheng2020.py  # Gate 1 + Gate 2
```

All three exit 0 on success.

## The one thing to know before using this

`S_ff_csl` defaults to a **one-sided** PSD. The collapse-model literature
publishes in the **two-sided** (delta-correlated) convention,
`<f(t)f(s)> = S delta(t-s)` with `S_th = 2 m gamma kB T`. Comparing against a
published bound without passing `convention=TWO_SIDED` is a factor-2 error in
`lambda`, and it is the failure mode that would have sunk the Gate 2
reproduction.

## Status

Gate 0 PASS · Gate 1 PASS · Gate 2 PASS · Gate 3 open.

Reproduces Zheng et al., Phys. Rev. Research **2**, 013057 (2020) at both
published contour points to the precision the paper quotes. See
`GATE_0_2_RESULTS.md` for what that does and does not establish — in short, it
validates transcription, parameters and convention, not the geometric factor,
because the anchor uses the same geometric factor.
