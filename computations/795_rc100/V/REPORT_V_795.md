# Report of the independent checker V — study 795 (RC100)

Code: `V/v_rc100.py` (csv module, hand-written bisection on y, stable form D(y) = y/(√(1+9y²)+3y), 200 iterations, check |g(y)−g_obs|/g_obs < 1e-12). Output: `V/v_output.txt`. Run: `python3 -I -B v_rc100.py <csv>`. Nothing was read in E/.

## Check 0
- 100 rows read.
- No anomaly: all rows have 0 < fDM < 1, Re > 0, Vc > 0, efDM > 0. No row removed.
- Outside the protocol: g(y) is indeed increasing (checked on a grid of y from 1e-6 to 1e6).

## Quantities
1. Median of f_S = **0.3234**
2. Median of fDM = **0.2900**
3. Median of r = **−0.0549**
4. χ²_ν = **5.0069**
5. r > 2: **13**; r < −2: **16**

## Verdicts (criteria of the protocol, unchanged)
- **R1: satisfied.** Median f_S = 0.3234 ∈ [0.31; 0.33]; median fDM = 0.2900 ∈ [0.28; 0.30].
- **R2: fails.** Median r = −0.0549 ∈ [−0.08; −0.02] (OK); 13 / 16 (OK); but χ²_ν = 5.0069 outside 2.37 ± 0.05 (gap declared).
- R3: to be established by comparison with E (not done by V).

## Outside the protocol (declared)
χ²_ν is dominated by a single galaxy: id 24 (U4 22199), f_S = 0.580, fDM = 0.02 ± 0.04, r = −14.00, r² = 196.0 (i.e. 1.96 of χ²_ν). Without it: Σr²/100 = 3.0472; without the 3 largest contributions (id 24, 5, 67): 2.7154. None of these values reaches 2.37: the cause of the gap to R2 (another transcription of row 24, another definition of χ²_ν, another error treatment in study 763) remains to be identified; to be checked against the published table.
