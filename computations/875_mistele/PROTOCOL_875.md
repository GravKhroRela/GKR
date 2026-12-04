# Protocol 875 — Lensing circular velocities (Mistele et al. 2024, table 1, provided by the author), fixed before computation
Data: untrusted/web/mistele24_table1_mrt.txt; samples All, LTG, ETG; 4 bins of M_b (edges 9.0/10.5/10.8/11.1/11.5).
Masses: log M_b = 10.2 / 10.65 / 10.95 / 11.25 (bin centres); log M* = 10.2 / 10.5 / 10.85 / 11.1 (Mistele's values for their NFWs).
Models (point-like baryons, V_c = sqrt(G M(<R)/R), no two-halo term):
 LAW; ΛCDM = M_b + f_c NFW (Kravtsov 2018); v4 = law up to the edge α(M) R200 (α = 0.22/0.41/0.56 at 10^10.5/10^11.5/10^12, constant beyond),
 then M_e + deposit + f_c[NFW(r) − NFW(R_e)]; v3 = same with edge 1.54 R200.
Diagonal χ², σ² = stat² + syst² (covariances not published). Two ranges: R ≤ 300 kpc (safe isolation); R ≤ 1 Mpc.
Criterion: v4 compatible if χ²(v4) − χ²(law) ≤ +4 per sample over R ≤ 300 kpc. Information: ≤ 1 Mpc; ETG against LTG.
Reservation: without covariance, the absolute χ² are indicative; only the differences between models matter.

# Part B (added after A, before computation) — environment (two-halo) term of Mistele 2024, appendix, eq. (B2)
g_e(R) = (4G/R) b_e ρ̄_m0 (1+z)/(2π) ∫ dk P_lin(k, z) [sin x/x − cos x], x = k (1+z) R, z = 0.2; b_e = 0.3 / 0.57 / 0.95 / 1.25
per bin (Mistele's calibration on the simulations of Wang 2016). V_c² = V_model² + g_e R, for ALL models. Same measurements and criterion.
Variant: b_e × 10^{±0.1}.
