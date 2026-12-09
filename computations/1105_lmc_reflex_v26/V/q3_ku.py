# Q3: K_u needed for a non-polarised LMC, and SPARC fraction kept polarised
# (per-galaxy thresholds V_inf(K_sp) taken from 1103/V/out_sparc_ks_q2.txt, Q1-2, Read-type profiles)
import numpy as np
K1 = 2.246e10          # Msun (km/s)^2/kpc per (km/s)^2   (1103)
J = 3.9e29/6.1e12      # J/m per Msun(km/s)^2/kpc
d = np.genfromtxt('/home/claude/gkr/dossier_1103/V/out_sparc_ks_q2.txt', dtype=None, encoding=None)
Vinf = np.array([r[-1] for r in d]); Q = np.array([r[1] for r in d])
print(f"N SPARC (Q1-2) = {len(Vinf)}")
for V in [16.5, 24.2, 28, 35, 40, 51]:
    Ku = K1*V**2
    print(f"V_inf={V:5.1f}: K_u={Ku:.2e} Msun(km/s)^2/kpc = {Ku*J:.1e} J/m (x{Ku/6.1e12:.1f}); SPARC with own threshold > V_inf (polarisable) = {np.mean(Vinf > V)*100:.1f} %")
