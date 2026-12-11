# Correspondence between the computed results of the paper and the scripts

The paper marks 86 numerical results as **C** (computed, then recomputed by a second, independent code) or **Ca** (computed once). This table links each of them to the script that produces it and gives the state of its verification in this repository.

**Possible states:**
- **reproduced**: the script runs from the repository and gives back the number in the paper;
- **script present**: the script is in the repository, but the number-by-number comparison has not been done yet;
- **missing data**: the script is present, but its input table was not kept;
- **to rebuild**: the original code was not kept and has to be rewritten.

Full validation pass (3 Dec. 2026): 139 scripts, 123 without error at the first pass; 9 of the 16 failures came from the running order or from missing arguments, fixed below and rerun without error; what remains is RC100 (data), 880 (run time) and one fragment.

**English outputs (4 Dec. 2026).** After the translation of the repository, every script was run again from the root and its text outputs were regenerated in English. The numbers were compared one by one with the previous outputs: they are identical for 86 outputs, including the variants (`833` modes, `838` `naif2h`/`rmax10`/`rmax40`, `843` `int`, `882` low/high). Exceptions, kept on purpose:
- `841_layer_crossing/E/e_841_output.txt` was regenerated with the dwarf velocity dispersions of `data/astro/dsph_822.csv` as updated on 3 Dec. (LVDB); only the eight dwarf lines differ from the earlier output.
- `809_depairing/E/e_809_output.txt` and `e_809c_output.txt` are historical outputs from before two corrections (exclusion of Ursa Major; attribute-name fix); the current scripts reproduce `e_809_output_excl.txt` and `e_809c_output_corr.txt`. Their labels were translated, their numbers left as they were.
- Outputs that cannot be regenerated here, translated by hand: `795_rc100` (input table not in the repository), `931_class` (needs the CLASS code), `932_bar_torque` (needs the 3 Gyr simulations), and three small ad hoc outputs of `809` and `845`.
- The output file names `run_principal.out` and `tests_principal.out` are kept; the corresponding mode is now called `main`.

Typical command, from the root: `python run.py <script> [arguments]`. `run.py` runs the script from the root and finds the neighbouring files that it opens by a bare name, including those of a script that it reads itself.

**Arguments and running order.**
- `882_cgm_sz` (E and V) takes the four f_CGM values per Mistele bin: `0.30 0.36 0.52 0.49` (central values, Das et al. 2023 and Bregman et al. 2022).
- `879_sparc_baryonic_halo/e_879b.py` reads the output of `e_879.py`: run `e_879.py` first.
- `817_GKR0_bench/V`: run `sB_fit.py` (Ud = 0.5 by default), then `sB_fit.py 0.6`, then `sB_robustness.py`, `sB_convergence.py`, `sI_degeneracy.py`, `sI_info.py`.
- `833_epoch_criterion/V`: run `v833_zones.py` before `v833_detail.py`, `v833_kids.py` and `v833_tests.py`.
- `881_lensing_cov_cgm/E/e_881c.py` takes f_CGM, β and the factor on b_e: `0.3 0.45 1.0` (reference case, Δχ² = +11.9).
- `880_lensing_dispersion/e_880.py` takes more than 20 minutes.
- `850d_selection/E/exact_edge.py` is a fragment read by another script of the same folder; it does not run on its own.
- `812_superspirals_bis/E/e_812.py` takes the table `computations/812_superspirals_bis/data/diteodoro23_ar5iv_2nd_extraction.csv` as argument.
- `795_rc100` expects the table of Nestor et al. 2023, which is not in the repository.
- Figures and intermediate files (`.png`, `.npz`, `.npy`) are written next to the scripts and are not tracked by git.

## Action, constants, estimator (sections 3 and 4)

| Result | Status | Script | State |
|---|---|---|---|
| Gravitational/inertial masses of the two branches, $(1-\gamma)/(1+\gamma)$ | D, C | `computations/922_even_estimator/equivalence_principle_branches.py` | reproduced |
| Even estimator: true dispersion recovered with 0, 10 and 45 % antiquanta; zero in the homogeneous mode | C | `computations/922_even_estimator/estimator_mixtures.py` | reproduced |
| Effect of the filter $\ell_f$ on $\sigma^2$ (≈ 1e-4 near $\sigma_*$, 0.2 % at 1 500 km/s) | C | `computations/922_even_estimator/estimator_mixtures.py` (column “filtered”) | reproduced (measured at 10 λ_C; scales as $\ell_f^2$) |
| Effective thresholds along NFW profiles (252–254 km/s; 275–500 km/s in a cluster) | C | — | to rebuild |
| Rotor integral, $\tilde G$, $\tilde D$, 3.53393 % departure from “simple” MOND | D, C | `computations/930_reconstructions/rotors_law_spinodal.py` | reproduced |
| Exponent $p$: speed $c_s^2 = c^2/(p-1)$, finiteness at black-hole cores | D, C | — | to rebuild |
| Speeds of the coupled system at $\gamma = 10^{-7}$ | Ca | — | to compute |
| Low-occupation limit in clusters | Ca | — | to rebuild |
| Lower bound on $\alpha$ (fast-moving dwarfs) | C | — | to rebuild |

## Canonical structure (section 5)

| Result | Status | Script | State |
|---|---|---|---|
| Normal energy of Stage II in exponential discs ($\max|P_{vac}|/|P|$, $\varepsilon_{II} \ge 0.55\,U_u$ or down to $-0.35\,U_u$) | C | — | to rebuild |
| Total normal density positive in these discs (factor > 1e9) | C | — | to rebuild |
| Static black hole: $N(r_s) = 0.3439$, $r_{UH} = 0.7095\,r_s$ | C | `computations/930_reconstructions/black_hole_probe.py` | reproduced (0.343889; 0.70955) |
| Matching to a prescribed flow profile, shift of $N(r_s)$, saddle branches | C | — | to rebuild |
| Adjoint of the local Lagrangian with frozen weights (6e-9) | C | `computations/925_checks/adjoint_positivity.py` | reproduced |

## Equations, phase selection (sections 6 and 7)

| Result | Status | Script | State |
|---|---|---|---|
| Effective potential of the condensate in the soft phase; expulsion $a_r$ | D, C | `computations/850d_selection/`, `computations/850_confinement/` | script present |
| Spinodal $g_* = 0.228\,a_0$, $\Sigma_* \simeq 30\,M_\odot\,\mathrm{pc^{-2}}$ | D, C | `computations/930_reconstructions/rotors_law_spinodal.py` | reproduced (0.2284 $a_0$; 29.5) |
| Birth: $g_b \gtrsim 4\,g_c$, minimum mass $\sim 10^5\,M_\odot$ | C | `computations/853_baryon_birth/`, `computations/850d_selection/` | script present |
| Birth probabilities (SPARC, Draco, Ursa Minor, Sextans, Leo II, Fornax) | C | `computations/853_baryon_birth/E/e_853.py`, `computations/847_spheroidal_dwarfs/` | script present |
| Propagation: selection cost 5 to 20 times below the spring energy | C | — | to identify |
| Critical radius of a soft pocket (~2 pc, ~0.4 pc) | Ca | — | to identify |
| Hot systems: Jeans dispersion, soft bubble ≤ 1.3 kpc, transition near $10^{13.1}\,M_\odot$ | C | `computations/859_two_fluids/`, `computations/860_ellipticals/`, `computations/809_depairing/` | script present |
| Mass added by a law extended to 1 Mpc (+90 %, +200 %) | C | `computations/843_gauss_edge/`, `computations/838_lensing_plateau/` | script present |

## Causal structure and weak field (sections 7 and 8)

| Result | Status | Script | State |
|---|---|---|---|
| Cones of Stage I, front speed of the clock | D, C | — | to rebuild |
| Group velocity of the condensate branches with the filter | C | `computations/922_even_estimator/filter_causality.py` | reproduced |
| Kinetic positivity: local flow at 0.9 c, relativistic mean flow | C | `computations/925_checks/adjoint_positivity.py` | reproduced |
| Nodal bound $\lambda_{kh} > 2.6\times10^{-68}$ | D, C | — | analytic formula; numerical check to rebuild |
| Solar system: $3\times10^{-18}\,\mathrm{m\,s^{-2}}$ at Saturn, $|Q_2| \simeq 6\times10^{-31}\,\mathrm{s^{-2}}$ | C | — | to rebuild |
| Wide binaries ($5\times10^{-5}$ at 10 000 AU; $1.2\times10^{-3}$ at 30 000 AU) | C | — | to rebuild |
| Motion relative to the foliation: correction $0.3\times4\gamma\Delta_\infty(w/c)^2/\alpha$, rigid regime | C | — | to rebuild |
| Effective $\alpha_1$, $\alpha_2$ parameters of Stage II (~1e-13); radiation of order $\alpha$ | Ca | — | analytic estimates |

## Cosmology (section 9)

| Result | Status | Script | State |
|---|---|---|---|
| Linear growth: dust rate for $\gamma$ from $10^{-7}$ to 0.5 | C | `computations/925_checks/linear_growth.py` | reproduced |
| Redistribution: signal suppressed by $(kR_G)^2$ | Ca | `computations/886_lss_cov/` | script present |
| CMB spectra and P(k): GKR = ΛCDM to ≲ 2e-8 (Y ≤ 1e-9, α = 1e-7), CLASS compared with Planck 2018 | C | `computations/931_class/` | reproduced (new, study 931) |

## Comparisons with data (section 10)

| Result | Status | Script | State |
|---|---|---|---|
| SPARC: bias −0.012 dex, scatter 0.133 dex (2 693 points); median reduced χ² 3.37, Υ = 0.43 | C | `computations/817_GKR0_bench/` (bench), `computations/833_epoch_criterion/` | script present |
| SPARC, 169 galaxies out of 175 within 5 % of the law | C | `computations/879_sparc_baryonic_halo/e_879.py`, `V/v_879.py` | reproduced |
| Disc correction up to 0.14 dex | C | — | to rebuild |
| Lensing (Mistele 2024): χ² = 63.6 / 72.6 / 115.5 | C | `computations/882_cgm_sz/E/e_882.py 0.30 0.36 0.52 0.49`; check `V/v_882.py` with the same arguments | reproduced (E: 63.6 / 72.6 / 115.5; V: G − law = −10.2) |
| Lensing: late types 41.6; uniform hot gas Δχ² = 11.9 | C | `computations/880_lensing_dispersion/`, `computations/881_lensing_cov_cgm/` | Δχ² = +11.9 reproduced by `e_881c.py 0.3 0.45 1.0`; 880 takes more than 15 min |
| KiDS-1000: law and “simple” function indistinguishable (χ² = 83.6 and 85.1) | C | (study 871) | to add |
| X-COP: $M_{dyn}/M_{HSE} = 1.05\pm0.14$ and $1.06\pm0.24$ | C | `computations/845_baryon_budget/` | script present |
| Bullet cluster: frozen cores | C | `computations/856_bullet/` | script present |
| X-ray groups frozen out to 100–500 kpc, +0.2 to +0.5 dex | C | `computations/860_ellipticals/` | script present |
| Superspirals (Di Teodoro 2023): 13 soft haloes, 2 frozen | C | `computations/861_superspirals_sigma/` | script present |
| Classical spheroidal dwarfs | C | `computations/847_spheroidal_dwarfs/`, `computations/854_dwarfs_sparc_clusters/` | script present |
| RC100: missing-mass fraction 0.32 predicted, 0.29 observed | C | `computations/795_rc100/` | missing data (transcription of table 3 of Nestor et al. 2023 not kept) |
| RC100 under the conservation rule | Ca | `computations/795_rc100/` | missing data |

## Halo surface density (paragraph "Pente centrale", study 1085, added 9 Dec. 2026)

The paper has moved on since the table above was built (version 21); studies 933 to 1084 are not in this repository yet. Rows are added from study 1085 on.

| Result | Status | Script | State |
|---|---|---|---|
| Burkert fits to the law-alone halo and to the SPARC data halo: median log ρ0r0 2.28 (law), 2.28–2.30 (data); paired difference ≈ 0; slopes in log M_b 0.19 and 0.20; r0 ∝ R_d^0.74–0.78 | C | `computations/1085_donato_law/E/e1085_t0.py`, `computations/1085_donato_law/V/v1085_analysis.py` | reproduced |
| Robustness at ±0.1 dex on the mass-to-light ratios (level ∓0.10–0.12 dex; slope difference 0.08 at −0.1 dex) | C | same scripts (variants in the outputs) | reproduced |
| Burkert peak field at x = 0.963, 1.599 G ρ0 r0; log ρ0r0 = 2.15 ⇔ peak field 0.28 a0 | D, C | `computations/1085_donato_law/E/a1085_burkert.py` | reproduced |

## Rotor cohesion and R_H (studies 1087 and 1088, added 9 Dec. 2026)

| Result | Status | Script | State |
|---|---|---|---|
| Rotor cohesion κ = 0.1 kpc² versus the law alone on SPARC: Δχ² −1510 (E) / −1847 (V), dwarfs −11 to −14 %, HSB −0.2 to −0.4 %, ρ0r0 conserved; ρ0r0 conserved (Υ_d free, D and i fixed) | C | `computations/1087_cohesion_vs_mond/E/e1087.py`, `E/e1087b.py`, `V/v1087_run.py`, `V/v1087_analyse.py` | reproduced |
| Robustness with distance, inclination and Υ_d free per galaxy: Δχ² −455/−502 (E) and −646/−729 (V) at κ = 0.1/0.3; per-galaxy κ rises with M_b (Spearman 0.70 E, 0.78 V) | C | `computations/1087_cohesion_vs_mond/E/e1087c.py`, `V/v1087r_run.py`, `V/v1087r_analyse.py` | reproduced |
| Effect of R_H on the charge field: ≤ 0.4 % at 50 kpc, 1–150 % at 0.3–1 Mpc in groups | Ca | `computations/1088_RH_role/E/e1088.py` (V: table only) | reproduced (E) |

## Weak lensing with covariance and R_H (study 1089, added 9 Dec. 2026)

| Result | Status | Script | State |
|---|---|---|---|
| KiDS-1000 isolated lenses (B21 Fig. 3), full covariance: GKR χ² 73–74 vs law 74–75 below 0.3 Mpc (28 points); Δχ²(R_H 2.2 Mpc − ∞) neutral; instability wavelength 1.4–2.7 Mpc for finite R_H | C | `computations/1089_lensing_covariance_RH/E/e1089.py`, `V/v1089_chi2.py` | reproduced |

## Open questions and bars (section 11)

| Result | Status | Script | State |
|---|---|---|---|
| Locking defect in virialised haloes | C | — | to rebuild |
| Crossing threshold and corresponding values of $\alpha$ | D, C | — | to rebuild |
| Bars: condensate density available out to corotation | C, Ca | — | to rebuild |
| Bars: torque of the free condensate, 0.07–0.17 of the ΛCDM torque, ℛ ≈ 1.24 at 5 Gyr (under the adiabatic hypothesis) | Ca | `computations/932_bar_torque/E/e_932_sim.py 300000`, then `e_932_analysis.py` | new (study 932), V to do |

## Primordial sector (appendix C)

| Result | Status | Script | State |
|---|---|---|---|
| Abundance $n_c \simeq 0.24$–$0.27\,m|\Psi_{min}|^2$ | Ca | `computations/925_checks/primordial_background.py` | reproduced (reconstruction) |
| Charge per quantum 0.1–0.3, at most 0.5 | Ca | `computations/925_checks/primordial_background.py` | reproduced (reconstruction) |
| Non-quadratic part 0.05–0.4 % at $T_{osc}$, below 1e-3 before 2.5–4 $t_{osc}$ | Ca | `computations/925_checks/primordial_background.py` | reproduced (reconstruction) |
| Amplification of perturbations ≤ $e^{5.4}$, no fragmentation | Ca | `computations/925_checks/primordial_perturbations.py` | reproduced (reconstruction) |
| Tracking of the induced minimum over 14 decades (0.75–1.05); $\rho_\Psi/\rho_{rad}$ | Ca | — | to rebuild |
| Condition (iii) on the sign of the charge | Ca | — | to rebuild |
| Inflationary isocurvature and tensor-to-scalar ratio | Ca | `computations/886_lss_cov/primordial/` | script present |

The results of the studies before entry 787, and those of entries 897 to 920, have no kept code: they are the “to rebuild” rows. The reconstructions already made are in `computations/922_even_estimator/`, `computations/925_checks/`, `computations/926_audit/` and `computations/930_reconstructions/`.

## Stiffening cohesion (study 1092, added 9 Dec. 2026)

| Result | Status | Script | State |
|---|---|---|---|
| κ(q) = κ0 U1''(q)^n on SPARC (D, i, Υ_d free): n = 2 beats constant κ by Δχ² −269 (E) / −270 (V); n = 1 by −39/−40 | C | `computations/1092_stiffening_cohesion/E/e1092c.py`, `E/e1092_analyse.py`, `V/fit.py`, `V/analyse.py` | reproduced |
| Per-galaxy κ0 versus M_b, κ0 continuous: Spearman 0.35 (E) / 0.33 (V) for n = 2, against 0.67/0.70 for constant κ (verdict PARTIEL) | C | `computations/1092_stiffening_cohesion/E/e1092d.py`, `V/fit_cont.py`, `V/analyse_cont.py` | reproduced |
| Same with distance fixed at the catalogue value: Spearman 0.318 (E) / 0.312 (V) for n = 2, 0.62 for constant κ; 12 of 14 massive spirals keep κ0 ≈ 30 kpc² | C | `computations/1092_stiffening_cohesion/E/e1092e.py`, `V/fit_fixD.py`, `V/analyse_fixD.py` | reproduced |

## Self-interaction of the condensate (study 1094, added 9 Dec. 2026)

| Result | Status | Script | State |
|---|---|---|---|
| Mean-field pressure of lambda4|Psi|^4 equals the rotor cohesion for a bounded domain, kappa_eq = hbar^2 a/(G m^3) | D | — (derivation in PROTOCOL/report) | reproduced (E and V) |
| Lyman-alpha (half-mode >= 44 h/Mpc) bounds kappa_eq <~ 1-2e-9 kpc^2; kappa = 0.1 kpc^2 gives k_1/2 ~ 0.13-0.21 h/Mpc | C | `computations/1094_self_interaction/E/e1094.py`, `V/t2_final.py` | reproduced |
| Thermalisation radius without Bose factor <~ 17-23 kpc for a Milky-Way-like halo at the cluster bound | Ca | `E/e1094.py`, `V/t134_numbers.py`, `V/t4_cluster_bose.py` | reproduced |

## Baryons as a radiator for the charge (study 1095, added 9 Dec. 2026)

| Result | Status | Script | State |
|---|---|---|---|
| No coupling lets baryons carry the charge's heat away: Liouville for Hamiltonian channels; required rate ~1e6-1e7 above CMB DM-baryon bounds, disk braking in ~4 Myr, CGM X-ray luminosity 10-70x too high (orders of magnitude) | Ca | `computations/1095_baryon_radiator/V/v_numbers.py` | V only (E's second-law argument was wrong for a degenerate charge) |

## Rotor cohesion as collisions of the charge (study 1096, added 9 Dec. 2026)

| Result | Status | Script | State |
|---|---|---|---|
| For a bounded domain the cohesion term equals a contact interaction, g = 4 pi G kappa lambda^3 m^2, a = G kappa lambda^3 m^3/hbar^2 (identity int|DP_c|^2 = int(rho-rho_bar)^2 checked numerically) | D | `computations/1096_cohesion_collisions/V/v1096.py` | reproduced (E and V) |
| Thermalisation of the whole domain for m >~ 4e-3 eV; condensate carries the law beyond 1 Mpc for all m in the window | Ca | `V/v1096.py` | reproduced (E and V, orders of magnitude) |
| Member galaxy of a non-polarisable cluster: selection cost reads only its own charge field; polarisable above V_min ~ 29-66 km/s (set by r_J/r_c, nearly independent of cluster mass) | D, C | `computations/1124_cluster_members_selection/E/e1124.py`, `V/q2.py` | reproduced (E and V) |
| No external-field effect on a polarised member (m_i = m_g, per-domain support, n_vac = 0); tidal residual <~2% of internal field at R_e | D | `computations/1124_cluster_members_selection/E/ANALYTIC (ANALYTIQUE.md)`, `V/q345.py` | reproduced (E and V) |
| X-COP: above the law and non-polarisable stable to R500 (12/12); M_dyn/M_HSE = 1.051 +- 0.137 (R500), 1.058 +- 0.237 (R200) with cosmic baryon fraction; law alone 0.673 +- 0.054 | C | `computations/1125_xcop_groups_v26_selection/E/e1125.py`, `V/xcop.py` | reproduced (E and V) |
| 16 X-ray groups (Gastaldello 2007): no robust contradiction with the v26 selection; cores bistable (hysteresis) | C | `computations/1125_xcop_groups_v26_selection/E/e1125.py`, `V/groups.py` | reproduced (E and V) |
| Coma UDGs (Freundlich+22, 11): all polarisable at d_mean (7/11 at projected d); isolated GKR law, no free parameter: chi2 = 28.7 (beta=0), 20.6 (beta=0.5); external-field reading chi2 ~ 137-158 | C | `computations/1126_coma_udgs_v26/E/e1126.py`, `V/c234.py` | reproduced (E and V) |
| Cluster cores in v26 = cold collisionless charge + BCG: total slope 1.4-1.6 (0.003-0.03 r200) vs 1.16 +- 0.05 observed; charge slope 1.0-1.4 at 5-20 kpc vs 0.50 +- 0.10 (Newman+13) -> failure | C | `computations/1127_cluster_inner_profiles/E/e1127.py`, `V/v1127.py` | reproduced (E and V) |
| Polarised domain of the central galaxy gives no cluster core: R1 adds a slope-1 phantom; R2 wall at 38-146 kpc, charge still cuspy, radiator cannot evacuate captured charge (16-37x phantom) | D, C | `computations/1128_central_galaxy_domain/E/e1128.py`, `V/v1128.py` | reproduced (E and V) |
| AGN-driven potential fluctuations (gas 1e10-1e11 Msun, 25-30 cycles) do not core the frozen charge of a cluster: effect confined below ~5 kpc, beta unchanged at 5-20 kpc | C | `computations/1129_agn_fluctuations_cluster_core/E/e1129.py`, `V/s1129.py` | reproduced (E and V, independent shell codes) |
| Isothermal (warm) cluster cores: BCG-set sigma gives no core; free sigma needs 450-650 km/s; a polarised core is forbidden by the area law (q/a0 = 1.8-3.2, surface density 400-1500 vs bound ~190 Msun/pc^2); Bose degeneracy D >= 1e3 in the mass window | D, C | `computations/1130_isothermal_cluster_cores/E/e1130.py`, `V/v1130.py` | reproduced (E and V) |
| Saturation of the support beyond a0: central polarised domain r_p = 15-42 kpc in clusters (rho > 13 a0^2/24 pi G sigma*^2), no regression elsewhere; not derivable from the rotors (polarisation reaches a0 only at infinite field); excess condensed charge sinks (steepens) | D, C | `computations/1131_saturation_beyond_a0/E/e1131.py`, `V/q1.py`-`q4.py` | reproduced (E and V) |
| Raising m to 10-300 eV: no known observational exclusion for a non-thermal (Affleck-Dine) charge; upper bound 1.8 eV is a construction constraint; warm dwarf centres need m ~ 300 eV; support and thermostat must be rewritten | C | `computations/1133_raising_boson_mass/V/v1133_degen.py`, `V/v1133_relic.py` | E analytic, V numeric (agree) |
