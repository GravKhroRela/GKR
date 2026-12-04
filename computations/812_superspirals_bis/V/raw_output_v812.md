# Raw output V 812

V_threshold =344.36 km/s ; ρ_c = 8.5331e-27 kg/m³

## Internal checks

- Freeman : peak at r = 2.1500 R_d, V_max/√(GM/R_d) = 0.62213 (expected ≈ 2.15 R_d and 0.6224).
- Freeman vs independent Hankel integral (V_num/V_Bessel − 1) : r=0.5R_d: +3.7e-07, r=1.0R_d: +4.4e-07, r=2.2R_d: -2.0e-07, r=4.0R_d: +2.1e-07, r=8.0R_d: -1.5e-07, r=12.0R_d: -1.7e-07
- Freeman at 200 R_d : V²R/(GM) = 1.00011 (expected → 1).
- NFW log M200=12 : R200 = 211.57 kpc, V200 = 142.60 km/s, c = 8.362, V(R200) = 142.60 km/s, V_max =165.42 km/s at r = 2.1626 r_s (theory : 165.42 km/s at 2.1626 r_s). Mean density within R200 / ρ_c = 200.00.
- Moster : log M* = 10.9 → log M200 = 12.778 (retour : 10.9000).
- Moster : log M* = 11.2 → log M200 = 13.538 (retour : 11.2000).
- Moster : log M* = 11.6 → log M200 = 14.559 (retour : 11.6000).
- Law : g_N = 1e-14 → g = 1.0702e-12 ; √(a0 g_N) = 1.0640e-12 ; g_N + a0 = 1.1321e-10.
- Law : g_N = 1e-12 → g = 1.1268e-11 ; √(a0 g_N) = 1.0640e-11 ; g_N + a0 = 1.1420e-10.
- Law : g_N = 1e-10 → g = 1.7323e-10 ; √(a0 g_N) = 1.0640e-10 ; g_N + a0 = 2.1320e-10.
- Law : g_N = 1e-08 → g = 1.0113e-08 ; √(a0 g_N) = 1.0640e-09 ; g_N + a0 = 1.0113e-08.
- Monotonicity of y − D(y) on [1e-6 ; 1e4] : True.

## Main convention (M1, R×1, B/T=0.2, [4;8])

| Object | Vflat | R_d (kpc) | log M_b | V_law | log M200(Moster) | V_F(M) | Δ_L | Δ_F | σ_L | σ_F | |Δ_L|/σ_L | |Δ_F|/σ_F | law OK | frozen OK | group | class | F family | log M200 F | logMh t3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC0338 | 234 | 5.49 | 11.251 | 271.1 | 13.54 | 355.3 | -0.064 | -0.181 | 0.050 | 0.112 | 1.28 | 1.62 | yes | yes | L | described by the law | capable | 12.18 | 12.1±0.3 |
| NGC1167 | 291 | 3.85 | 11.251 | 282.7 | 13.54 | 338.1 | +0.013 | -0.065 | 0.052 | 0.113 | 0.24 | 0.58 | yes | yes | L | described by the law | capable | 12.88 | 12.7±0.3 |
| NGC1324 | 261 | 6.06 | 11.241 | 263.6 | 13.54 | 359.3 | -0.004 | -0.139 | 0.046 | 0.110 | 0.09 | 1.26 | yes | yes | L | described by the law | capable | 12.59 | 12.6±0.4 |
| NGC2599 | 176 | 6.51 | 10.964 | 217.9 | 12.78 | 259.4 | -0.093 | -0.168 | 0.094 | 0.137 | 0.99 | 1.23 | yes | yes | L | described by the law | capable | 11.88 | 11.7±0.2 |
| NGC2713 | 276 | 9.08 | 11.521 | 307.1 | 14.30 | 528.7 | -0.046 | -0.282 | 0.053 | 0.113 | 0.88 | 2.49 | yes | no | L | described by the law | capable | 12.52 | 12.2±0.3 |
| NGC2862 | 260 | 5.30 | 11.333 | 289.5 | 13.79 | 387.9 | -0.047 | -0.174 | 0.044 | 0.109 | 1.05 | 1.59 | yes | yes | L | described by the law | capable | 12.36 | 12.4±0.2 |
| NGC5440 | 303 | 5.22 | 11.279 | 277.9 | 13.54 | 354.9 | +0.038 | -0.069 | 0.046 | 0.110 | 0.81 | 0.62 | yes | yes | L | no | capable | 12.99 | 12.6±0.1 |
| NGC5533 | 223 | 4.37 | 11.019 | 235.0 | 12.78 | 256.2 | -0.023 | -0.060 | 0.043 | 0.109 | 0.53 | 0.55 | yes | yes | L | described by the law | capable | 12.33 | 12.2±0.1 |
| NGC5635 | 354 | 4.79 | 11.241 | 271.5 | 13.54 | 345.7 | +0.115 | +0.010 | 0.039 | 0.107 | 2.95 | 0.10 | no | yes | H | goes frozen | capable | 13.63 | 13.4±0.5 |
| NGC5790 | 292 | 7.83 | 11.527 | 316.7 | 14.30 | 509.2 | -0.035 | -0.242 | 0.052 | 0.113 | 0.68 | 2.14 | yes | no | L | described by the law | capable | 12.59 | 12.7±0.3 |
| UGC02849 | 231 | 9.23 | 11.264 | 258.9 | 13.54 | 391.6 | -0.050 | -0.229 | 0.083 | 0.130 | 0.60 | 1.76 | yes | yes | L | described by the law | capable | 12.34 | 12.3±0.3 |
| UGC02885 | 278 | 7.33 | 11.297 | 270.1 | 13.54 | 376.7 | +0.013 | -0.132 | 0.051 | 0.112 | 0.25 | 1.17 | yes | yes | L | described by the law | capable | 12.72 | 12.5±0.2 |
| UGC08179 | 318 | 10.39 | 11.497 | 297.0 | 14.05 | 500.9 | +0.030 | -0.197 | 0.044 | 0.109 | 0.67 | 1.80 | yes | yes | L | described by the law | capable | 12.92 | 12.6±0.4 |
| UGC12591 | 450 | 7.17 | 11.611 | 341.1 | 14.56 | 542.6 | +0.120 | -0.081 | 0.057 | 0.115 | 2.11 | 0.71 | no | yes | H | goes frozen | capable | 13.87 | 14.0±0.8 |
| UGC12811 | 346 | 9.77 | 11.621 | 330.1 | 14.56 | 593.3 | +0.020 | -0.234 | 0.061 | 0.117 | 0.33 | 2.00 | yes | yes | H | described by the law | capable | 13.01 | 12.8±0.2 |

T1 : weighted mean Δ_L(L) = -0.0149 ± 0.0147 dex → satisfait (|m|/e = 1.01)
T2 = 2/3 ; T3 = 11/12 ; H described by the law = 1
VERDICT : SUPPORTED
Monotonicity of the F family checked for all : True

## Chain check :14/15 (threshold 12)

- NGC0338 : capable, log M200F = 12.18, logMh = 12.1±0.3 → OK
- NGC1167 : capable, log M200F = 12.88, logMh = 12.7±0.3 → OK
- NGC1324 : capable, log M200F = 12.59, logMh = 12.6±0.4 → OK
- NGC2599 : capable, log M200F = 11.88, logMh = 11.7±0.2 → OK
- NGC2713 : capable, log M200F = 12.52, logMh = 12.2±0.3 → OK
- NGC2862 : capable, log M200F = 12.36, logMh = 12.4±0.2 → OK
- NGC5440 : capable, log M200F = 12.99, logMh = 12.6±0.1 → outside 2σ
- NGC5533 : capable, log M200F = 12.33, logMh = 12.2±0.1 → OK
- NGC5635 : capable, log M200F = 13.63, logMh = 13.4±0.5 → OK
- NGC5790 : capable, log M200F = 12.59, logMh = 12.7±0.3 → OK
- UGC02849 : capable, log M200F = 12.34, logMh = 12.3±0.3 → OK
- UGC02885 : capable, log M200F = 12.72, logMh = 12.5±0.2 → OK
- UGC08179 : capable, log M200F = 12.92, logMh = 12.6±0.4 → OK
- UGC12591 : capable, log M200F = 13.87, logMh = 14.0±0.8 → OK
- UGC12811 : capable, log M200F = 13.01, logMh = 12.8±0.2 → OK

## Robustesse

### M2
T1 = -0.0115 ± 0.0181 (ok) ; T2 = 2/3 ; T3 = 11/12 ; H law = 1 → SUPPORTED
  - NGC5635 : Δ_L=+0.144 (z=2.65), Δ_F=+0.053 (z=0.47), F=capable 13.71 → goes frozen
  - UGC12591 : Δ_L=+0.088 (z=1.24), Δ_F=-0.118 (z=0.96), F=capable 13.76 → goes frozen
  - UGC12811 : Δ_L=+0.077 (z=1.29), Δ_F=-0.152 (z=1.30), F=capable 13.15 → described by the law
  - L not described by the law : NGC5440(Δ_L=+0.064,zL=1.11,zF=0.22)

### M3
T1 = -0.0615 ± 0.0187 (failure) ; T2 = 1/3 ; T3 = 11/12 ; H law = 2 → REFUTED
  - NGC5635 : Δ_L=+0.093 (z=1.65), Δ_F=-0.021 (z=0.18), F=capable 13.54 → goes frozen
  - UGC12591 : Δ_L=+0.030 (z=0.42), Δ_F=-0.181 (z=1.47), F=capable 13.46 → described by the law
  - UGC12811 : Δ_L=+0.027 (z=0.45), Δ_F=-0.225 (z=1.92), F=capable 13.03 → described by the law
  - L not described by the law : NGC5533(Δ_L=-0.095,zL=1.64,zF=1.56)

### R×1,4
T1 = +0.0005 ± 0.0147 (ok) ; T2 = 2/3 ; T3 = 11/12 ; H law = 1 → SUPPORTED
  - NGC5635 : Δ_L=+0.133 (z=3.41), Δ_F=-0.015 (z=0.14), F=capable 13.44 → goes frozen
  - UGC12591 : Δ_L=+0.139 (z=2.43), Δ_F=-0.123 (z=1.07), F=capable 13.71 → goes frozen
  - UGC12811 : Δ_L=+0.035 (z=0.57), Δ_F=-0.279 (z=2.38), F=capable 13.03 → described by the law
  - L not described by the law : NGC5440(Δ_L=+0.055,zL=1.18,zF=0.84)

| Object | Vflat | R_d (kpc) | log M_b | V_law | log M200(Moster) | V_F(M) | Δ_L | Δ_F | σ_L | σ_F | |Δ_L|/σ_L | |Δ_F|/σ_F | law OK | frozen OK | group | class | F family | log M200 F | logMh t3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC0338 | 234 | 7.69 | 11.251 | 261.2 | 13.54 | 377.4 | -0.048 | -0.208 | 0.050 | 0.112 | 0.95 | 1.86 | yes | yes | L | described by the law | capable | 12.33 | 12.1±0.3 |
| NGC1167 | 291 | 5.39 | 11.251 | 269.1 | 13.54 | 352.9 | +0.034 | -0.084 | 0.052 | 0.113 | 0.65 | 0.74 | yes | yes | L | described by the law | capable | 12.90 | 12.7±0.3 |
| NGC1324 | 261 | 8.48 | 11.241 | 254.9 | 13.54 | 383.4 | +0.010 | -0.167 | 0.046 | 0.110 | 0.22 | 1.52 | yes | yes | L | described by the law | capable | 12.62 | 12.6±0.4 |
| NGC2599 | 176 | 9.11 | 10.964 | 212.7 | 12.78 | 266.4 | -0.082 | -0.180 | 0.094 | 0.137 | 0.88 | 1.31 | yes | yes | L | described by the law | capable | 11.99 | 11.7±0.2 |
| NGC2713 | 276 | 12.71 | 11.521 | 297.7 | 14.30 | 582.2 | -0.033 | -0.324 | 0.053 | 0.113 | 0.62 | 2.86 | yes | no | L | described by the law | capable | 12.61 | 12.2±0.3 |
| NGC2862 | 260 | 7.42 | 11.333 | 277.7 | 13.79 | 415.0 | -0.029 | -0.203 | 0.044 | 0.109 | 0.64 | 1.86 | yes | yes | L | described by the law | capable | 12.50 | 12.4±0.2 |
| NGC5440 | 303 | 7.31 | 11.279 | 267.0 | 13.54 | 375.4 | +0.055 | -0.093 | 0.046 | 0.110 | 1.18 | 0.84 | yes | yes | L | no | capable | 12.96 | 12.6±0.1 |
| NGC5533 | 223 | 6.12 | 11.019 | 226.7 | 12.78 | 261.1 | -0.007 | -0.068 | 0.043 | 0.109 | 0.17 | 0.63 | yes | yes | L | described by the law | capable | 12.39 | 12.2±0.1 |
| NGC5635 | 354 | 6.70 | 11.241 | 260.7 | 13.54 | 366.1 | +0.133 | -0.015 | 0.039 | 0.107 | 3.41 | 0.14 | no | yes | H | goes frozen | capable | 13.44 | 13.4±0.5 |
| NGC5790 | 292 | 10.96 | 11.527 | 305.4 | 14.30 | 558.9 | -0.019 | -0.282 | 0.052 | 0.113 | 0.37 | 2.50 | yes | no | L | described by the law | capable | 12.69 | 12.7±0.3 |
| UGC02849 | 231 | 12.93 | 11.264 | 252.8 | 13.54 | 416.7 | -0.039 | -0.256 | 0.083 | 0.130 | 0.47 | 1.97 | yes | yes | L | described by the law | capable | 12.41 | 12.3±0.3 |
| UGC02885 | 278 | 10.26 | 11.297 | 262.0 | 13.54 | 400.9 | +0.026 | -0.159 | 0.051 | 0.112 | 0.50 | 1.42 | yes | yes | L | described by the law | capable | 12.73 | 12.5±0.2 |
| UGC08179 | 318 | 14.54 | 11.497 | 289.1 | 14.05 | 544.4 | +0.041 | -0.234 | 0.044 | 0.109 | 0.93 | 2.13 | yes | no | L | described by the law | capable | 12.92 | 12.6±0.4 |
| UGC12591 | 450 | 10.04 | 11.611 | 326.9 | 14.56 | 597.6 | +0.139 | -0.123 | 0.057 | 0.115 | 2.43 | 1.07 | no | yes | H | goes frozen | capable | 13.71 | 14.0±0.8 |
| UGC12811 | 346 | 13.68 | 11.621 | 319.4 | 14.56 | 657.8 | +0.035 | -0.279 | 0.061 | 0.117 | 0.57 | 2.38 | yes | no | H | described by the law | capable | 13.03 | 12.8±0.2 |

### B/T=0
T1 = -0.0164 ± 0.0147 (ok) ; T2 = 2/3 ; T3 = 11/12 ; H law = 1 → SUPPORTED
  - NGC5635 : Δ_L=+0.111 (z=2.84), Δ_F=+0.008 (z=0.08), F=capable 13.61 → goes frozen
  - UGC12591 : Δ_L=+0.120 (z=2.11), Δ_F=-0.081 (z=0.71), F=capable 13.87 → goes frozen
  - UGC12811 : Δ_L=+0.020 (z=0.33), Δ_F=-0.234 (z=2.00), F=capable 13.01 → described by the law
  - L not described by the law : NGC5440(Δ_L=+0.038,zL=0.81,zF=0.62)

| Object | Vflat | R_d (kpc) | log M_b | V_law | log M200(Moster) | V_F(M) | Δ_L | Δ_F | σ_L | σ_F | |Δ_L|/σ_L | |Δ_F|/σ_F | law OK | frozen OK | group | class | F family | log M200 F | logMh t3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC0338 | 234 | 5.49 | 11.251 | 271.1 | 13.54 | 355.3 | -0.064 | -0.181 | 0.050 | 0.112 | 1.28 | 1.62 | yes | yes | L | described by the law | capable | 12.18 | 12.1±0.3 |
| NGC1167 | 291 | 3.85 | 11.251 | 285.7 | 13.54 | 339.9 | +0.008 | -0.067 | 0.052 | 0.113 | 0.15 | 0.60 | yes | yes | L | described by the law | capable | 12.85 | 12.7±0.3 |
| NGC1324 | 261 | 6.06 | 11.241 | 266.1 | 13.54 | 360.5 | -0.008 | -0.140 | 0.046 | 0.110 | 0.18 | 1.27 | yes | yes | L | described by the law | capable | 12.57 | 12.6±0.4 |
| NGC2599 | 176 | 6.51 | 10.964 | 217.9 | 12.78 | 259.4 | -0.093 | -0.168 | 0.094 | 0.137 | 0.99 | 1.23 | yes | yes | L | described by the law | capable | 11.88 | 11.7±0.2 |
| NGC2713 | 276 | 9.08 | 11.521 | 310.2 | 14.30 | 529.8 | -0.051 | -0.283 | 0.053 | 0.113 | 0.96 | 2.50 | yes | no | L | described by the law | capable | 12.50 | 12.2±0.3 |
| NGC2862 | 260 | 5.30 | 11.333 | 289.5 | 13.79 | 387.9 | -0.047 | -0.174 | 0.044 | 0.109 | 1.05 | 1.59 | yes | yes | L | described by the law | capable | 12.36 | 12.4±0.2 |
| NGC5440 | 303 | 5.22 | 11.279 | 277.9 | 13.54 | 354.9 | +0.038 | -0.069 | 0.046 | 0.110 | 0.81 | 0.62 | yes | yes | L | no | capable | 12.99 | 12.6±0.1 |
| NGC5533 | 223 | 4.37 | 11.019 | 235.0 | 12.78 | 256.2 | -0.023 | -0.060 | 0.043 | 0.109 | 0.53 | 0.55 | yes | yes | L | described by the law | capable | 12.33 | 12.2±0.1 |
| NGC5635 | 354 | 4.79 | 11.241 | 274.3 | 13.54 | 347.2 | +0.111 | +0.008 | 0.039 | 0.107 | 2.84 | 0.08 | no | yes | H | goes frozen | capable | 13.61 | 13.4±0.5 |
| NGC5790 | 292 | 7.83 | 11.527 | 316.7 | 14.30 | 509.2 | -0.035 | -0.242 | 0.052 | 0.113 | 0.68 | 2.14 | yes | no | L | described by the law | capable | 12.59 | 12.7±0.3 |
| UGC02849 | 231 | 9.23 | 11.264 | 258.9 | 13.54 | 391.6 | -0.050 | -0.229 | 0.083 | 0.130 | 0.60 | 1.76 | yes | yes | L | described by the law | capable | 12.34 | 12.3±0.3 |
| UGC02885 | 278 | 7.33 | 11.297 | 270.1 | 13.54 | 376.7 | +0.013 | -0.132 | 0.051 | 0.112 | 0.25 | 1.17 | yes | yes | L | described by the law | capable | 12.72 | 12.5±0.2 |
| UGC08179 | 318 | 10.39 | 11.497 | 299.5 | 14.05 | 501.7 | +0.026 | -0.198 | 0.044 | 0.109 | 0.59 | 1.81 | yes | yes | L | described by the law | capable | 12.91 | 12.6±0.4 |
| UGC12591 | 450 | 7.17 | 11.611 | 341.1 | 14.56 | 542.6 | +0.120 | -0.081 | 0.057 | 0.115 | 2.11 | 0.71 | no | yes | H | goes frozen | capable | 13.87 | 14.0±0.8 |
| UGC12811 | 346 | 9.77 | 11.621 | 330.1 | 14.56 | 593.3 | +0.020 | -0.234 | 0.061 | 0.117 | 0.33 | 2.00 | yes | yes | H | described by the law | capable | 13.01 | 12.8±0.2 |

### B/T=0,4
T1 = -0.0133 ± 0.0147 (ok) ; T2 = 2/3 ; T3 = 11/12 ; H law = 1 → SUPPORTED
  - NGC5635 : Δ_L=+0.120 (z=3.07), Δ_F=+0.012 (z=0.11), F=capable 13.64 → goes frozen
  - UGC12591 : Δ_L=+0.120 (z=2.11), Δ_F=-0.081 (z=0.71), F=capable 13.87 → goes frozen
  - UGC12811 : Δ_L=+0.020 (z=0.33), Δ_F=-0.234 (z=2.00), F=capable 13.01 → described by the law
  - L not described by the law : NGC5440(Δ_L=+0.038,zL=0.81,zF=0.62)

### window [3;6]
T1 = -0.0293 ± 0.0147 (ok) ; T2 = 2/3 ; T3 = 9/12 ; H law = 1 → SUPPORTED
  - NGC5635 : Δ_L=+0.097 (z=2.50), Δ_F=+0.025 (z=0.24), F=capable 13.81 → goes frozen
  - UGC12591 : Δ_L=+0.100 (z=1.75), Δ_F=-0.052 (z=0.45), F=capable 14.02 → goes frozen
  - UGC12811 : Δ_L=+0.005 (z=0.07), Δ_F=-0.198 (z=1.69), F=capable 12.97 → described by the law
  - L not described by the law : NGC0338(Δ_L=-0.080,zL=1.60,zF=1.46), NGC2862(Δ_L=-0.066,zL=1.48,zF=1.42), NGC5533(Δ_L=-0.035,zL=0.81,zF=0.51)

### window [6;12]
T1 = +0.0078 ± 0.0147 (ok) ; T2 = 2/3 ; T3 = 10/12 ; H law = 1 → SUPPORTED
  - NGC5635 : Δ_L=+0.141 (z=3.61), Δ_F=-0.019 (z=0.18), F=capable 13.41 → goes frozen
  - UGC12591 : Δ_L=+0.150 (z=2.63), Δ_F=-0.131 (z=1.14), F=capable 13.70 → goes frozen
  - UGC12811 : Δ_L=+0.044 (z=0.73), Δ_F=-0.288 (z=2.45), F=capable 13.04 → described by the law
  - L not described by the law : NGC1167(Δ_L=+0.042,zL=0.80,zF=0.78), NGC5440(Δ_L=+0.062,zL=1.35,zF=0.89)

| Object | Vflat | R_d (kpc) | log M_b | V_law | log M200(Moster) | V_F(M) | Δ_L | Δ_F | σ_L | σ_F | |Δ_L|/σ_L | |Δ_F|/σ_F | law OK | frozen OK | group | class | F family | log M200 F | logMh t3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NGC0338 | 234 | 5.49 | 11.251 | 256.0 | 13.54 | 381.5 | -0.039 | -0.212 | 0.050 | 0.112 | 0.78 | 1.90 | yes | yes | L | described by the law | capable | 12.37 | 12.1±0.3 |
| NGC1167 | 291 | 3.85 | 11.251 | 264.1 | 13.54 | 355.9 | +0.042 | -0.087 | 0.052 | 0.113 | 0.80 | 0.78 | yes | yes | L | no | capable | 12.91 | 12.7±0.3 |
| NGC1324 | 261 | 6.06 | 11.241 | 250.7 | 13.54 | 388.0 | +0.017 | -0.172 | 0.046 | 0.110 | 0.38 | 1.56 | yes | yes | L | described by the law | capable | 12.64 | 12.6±0.4 |
| NGC2599 | 176 | 6.51 | 10.964 | 209.4 | 12.78 | 267.1 | -0.076 | -0.181 | 0.094 | 0.137 | 0.80 | 1.32 | yes | yes | L | described by the law | capable | 12.01 | 11.7±0.2 |
| NGC2713 | 276 | 9.08 | 11.521 | 292.3 | 14.30 | 593.0 | -0.025 | -0.332 | 0.053 | 0.113 | 0.47 | 2.93 | yes | no | L | described by the law | capable | 12.64 | 12.2±0.3 |
| NGC2862 | 260 | 5.30 | 11.333 | 271.4 | 13.79 | 420.1 | -0.019 | -0.208 | 0.044 | 0.109 | 0.42 | 1.90 | yes | yes | L | described by the law | capable | 12.54 | 12.4±0.2 |
| NGC5440 | 303 | 5.22 | 11.279 | 262.4 | 13.54 | 379.4 | +0.062 | -0.098 | 0.046 | 0.110 | 1.35 | 0.89 | yes | yes | L | no | capable | 12.96 | 12.6±0.1 |
| NGC5533 | 223 | 4.37 | 11.019 | 223.9 | 12.78 | 261.9 | -0.002 | -0.070 | 0.043 | 0.109 | 0.04 | 0.64 | yes | yes | L | described by the law | capable | 12.40 | 12.2±0.1 |
| NGC5635 | 354 | 4.79 | 11.241 | 256.0 | 13.54 | 370.1 | +0.141 | -0.019 | 0.039 | 0.107 | 3.61 | 0.18 | no | yes | H | goes frozen | capable | 13.41 | 13.4±0.5 |
| NGC5790 | 292 | 7.83 | 11.527 | 298.6 | 14.30 | 568.9 | -0.010 | -0.290 | 0.052 | 0.113 | 0.19 | 2.57 | yes | no | L | described by the law | capable | 12.72 | 12.7±0.3 |
| UGC02849 | 231 | 9.23 | 11.264 | 248.8 | 13.54 | 421.1 | -0.032 | -0.261 | 0.083 | 0.130 | 0.39 | 2.01 | yes | no | L | described by the law | capable | 12.43 | 12.3±0.3 |
| UGC02885 | 278 | 7.33 | 11.297 | 258.5 | 13.54 | 405.5 | +0.032 | -0.164 | 0.051 | 0.112 | 0.62 | 1.46 | yes | yes | L | described by the law | capable | 12.74 | 12.5±0.2 |
| UGC08179 | 318 | 10.39 | 11.497 | 286.4 | 14.05 | 553.3 | +0.046 | -0.240 | 0.044 | 0.109 | 1.03 | 2.20 | yes | no | L | described by the law | capable | 12.93 | 12.6±0.4 |
| UGC12591 | 450 | 7.17 | 11.611 | 318.5 | 14.56 | 608.7 | +0.150 | -0.131 | 0.057 | 0.115 | 2.63 | 1.14 | no | yes | H | goes frozen | capable | 13.70 | 14.0±0.8 |
| UGC12811 | 346 | 9.77 | 11.621 | 312.3 | 14.56 | 671.0 | +0.044 | -0.288 | 0.061 | 0.117 | 0.73 | 2.45 | yes | no | H | described by the law | capable | 13.04 | 12.8±0.2 |

## Information : without NGC5635 and UGC12591

T1 = -0.0149 ± 0.0147 ; T2 = 0/1 ; T3 = 11/12 ; H law = 1 → NOT SUPPORTED (T2=0/1)

## Information : Δ_L vs V_flat

Weighted slope (15 obj.) : +0.0887 ± 0.0232 dex per 100 km/s (intercept at 300 km/s +0.0160) ; χ² = 5.07 / 13
Unweighted slope : +0.0830 dex per 100 km/s
Weighted means : L = -0.0149 ± 0.0147, H = +0.0959 ± 0.0285 ; saut H−L = +0.1108 ± 0.0321 dex
Slope + step at the threshold model : slope +0.0666 ± 0.0369 /100 km/s, saut +0.0393 ± 0.0510 dex
Slope on L only : +0.0786 ± 0.0443 /100 km/s
  NGC0338 V=234 Δ_L=-0.064
  NGC1167 V=291 Δ_L=+0.013
  NGC1324 V=261 Δ_L=-0.004
  NGC2599 V=176 Δ_L=-0.093
  NGC2713 V=276 Δ_L=-0.046
  NGC2862 V=260 Δ_L=-0.047
  NGC5440 V=303 Δ_L=+0.038
  NGC5533 V=223 Δ_L=-0.023
  NGC5635 V=354 Δ_L=+0.115
  NGC5790 V=292 Δ_L=-0.035
  UGC02849 V=231 Δ_L=-0.050
  UGC02885 V=278 Δ_L=+0.013
  UGC08179 V=318 Δ_L=+0.030
  UGC12591 V=450 Δ_L=+0.120
  UGC12811 V=346 Δ_L=+0.020
