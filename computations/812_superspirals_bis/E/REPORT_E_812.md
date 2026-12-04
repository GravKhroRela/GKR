# Report E — study 812 (810bis, super-spirals)

Computation in line with `PROTOCOL_812.md`. Script: `e_812.py`. Raw output: `e_812_output.txt`.

## Internal checks
- **Freeman disc.** Peak of V/√(GM/R_d) = 0.6221 at r = 2.150 R_d. The value “0.6232” printed in the script as a reference was a memory error on my part: the exact value is √0.3870 = 0.622. The computation is therefore correct.
- **Law.** V⁴/(G M a0) = 1.014 for a point mass of 1e11 M☉ at 1 Mpc. This is the expected O(y) deviation: g = B(y + 3y² + …), with y ≈ 2e-3. The asymptote is correct.

## Main convention (M1, R×1, B/T = 0.2, window [4; 8] R_d)

Full results in the raw output.

| | Result |
|---|---|
| **T1** | ⟨Δ_L⟩(L) = −0.015 ± 0.015 dex: met. Extended baryons remove the “LAW IN DIFFICULTY” of 810; the deviation came from the point-like asymptote. |
| **T2** | 2/3: NGC5635 (Δ_L = +0.115, Δ_F = +0.010) and UGC12591 (+0.120 / −0.081) pass as frozen. UGC12811 (+0.020 / −0.234) is described by the law. |
| **T3** | 11/12. NGC5440 slightly prefers the frozen phase. |
| **Main verdict** | **SUPPORTED** |
| **Chain check** | 14/15: family F recovers the log M_h of table 3. The chain is validated. |

## Robustness

| Variant | T1 | T2 | T3 | Verdict |
|---|---|---|---|---|
| M2 (W1, Υ = 0.6) | yes | 2/3 | 10/12 | SUPPORTED |
| **M3 (W1, Υ = 0.9)** | **no (−0.061)** | **1/3** | 9/12 | **REFUTED** (UGC12591 and UGC12811 described by the law) |
| R×1.4 | yes | 2/3 | 11/12 | SUPPORTED |
| B/T = 0 | yes | 2/3 | 11/12 | SUPPORTED |
| B/T = 0.4 | yes | 2/3 | 11/12 | SUPPORTED |
| Window [3; 6] | yes | 2/3 | 9/12 | SUPPORTED |
| Window [6; 12] | yes | 2/3 | 10/12 | SUPPORTED |

Hence the verdict in the sense of the protocol: **FRAGILE SUPPORTED**.

## Information (no effect on the verdict)
- **Without NGC5635 and UGC12591** (decompositions “extremely uncertain” according to the authors): T2 = 0/1, verdict NOT SUPPORTED. The only two objects that pass as frozen are precisely those the authors judge least reliable.
- **Trend of Δ_L over the L objects.** The fit gives Δ_L = +0.036 + 0.45 log(V/V_thr). Residuals of the H objects with respect to this extrapolation:

| Object | Residual |
|---|---|
| NGC5635 | +1.9 σ |
| UGC12591 | +0.6 σ |
| UGC12811 | −0.3 σ |

  No significant jump is seen at the threshold: the excess of the H objects is compatible with the continuous trend of the L objects.
- **Family F**: “capable” for 15 objects out of 15. A free halo reproduces everything, which leaves the frozen phase without discriminating power without the Moster constraint.

## Reading (I)
The “SUPPORTED” verdict is carried only by the two least reliable objects. It flips with a plausible stellar M/L (Υ_W1 = 0.9), and the data show no step at the threshold. The test does not refute σ*, but it does not give it significant support.
