"""817-V information (no effect on the verdict) :
(1) eta = M_b/(f_b M200) on SPARC ; (2) f_cov per mass bin ; (3) R_eq of an elliptical (Moster halo) versus a disc
(halo of the SPARC relation) of the same mass ; (4) A : numerical bound on the effect of Delta L_self on a planet."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *

HERE = os.path.dirname(os.path.abspath(__file__))
F = dict(np.load(os.path.join(HERE, 'fits_Ud0.5.npz')))
RES = np.load(os.path.join(HERE, 'sB_res.npy'), allow_pickle=True).item()
P = RES['P']
cov = np.array([r['covered'] for r in P]); Q = F['Q']
eta = F['Mblast'] / (FB * 10**F['lm'])
print("=== (1) eta = M_b,last / (f_b M200), fits of B (Ud = 0.5) ===")
for lab, m in [("175", np.ones(175, bool)), ("Q = 1", Q == 1), ("covered", cov), ("not covered", ~cov),
               ("Q = 1 excluding bounds log M200 = 8", (Q == 1) & (F['lm'] > 8.001))]:
    e = eta[m]
    print(f"  {lab:32s} n = {m.sum():3d} : median = {np.median(e):.3f} ; 16/84 % = {np.percentile(e,16):.3f} / {np.percentile(e,84):.3f} ; "
          f"fraction eta > 1 = {np.mean(e > 1):.2f} ; eta < 0,1 : {np.mean(e < 0.1):.2f}")
lmb = np.log10(F['Mblast'])
print("\n=== (2) f_cov (main) and median eta per bin of log M_b,last ===")
for lo, hi in [(7, 8.5), (8.5, 9.5), (9.5, 10.5), (10.5, 11), (11, 12)]:
    s = (lmb >= lo) & (lmb < hi)
    print(f"  [{lo} ; {hi}) : n = {s.sum():3d} ; f_cov = {cov[s].mean():.2f} ; median eta = {np.median(eta[s]):.3f} ; "
          f"Q=1 : n = {(s & (Q==1)).sum()}, f_cov = {cov[s & (Q==1)].mean() if (s & (Q==1)).any() else np.nan:.2f}")

rel = np.load(os.path.join(HERE, 'relation_E.npz')); a, b = float(rel['a']), float(rel['b'])
print("\n=== (3) Elliptical (Moster halo, M* = M_b) versus disc (SPARC relation), l_w = 100 pc, delta = 1, R in [3 R_M ; 30 R200] ===")
print(" log M_b | ellip. : log M200  margin  R_eq(kpc) | disc : log M200  margin  R_eq(kpc)")
for l in [9.0, 9.5, 10.0, 10.5, 10.75, 11.0, 11.25, 11.5]:
    Mb = 10**l; out = []
    for M200 in (moster_M200(Mb), 10**(a + b * l)):
        c = 10**logc_DM(M200)
        t = tenue(lambda R: G * Mb * MSUN / R**2, lambda R: Mc_halo(R, M200, c), 3 * RM(Mb), 30 * R200_of(M200), 100.0)
        out.append(f"{np.log10(M200):7.3f} {t['marge_max']:6.3f} {t['R_eq']/KPC:8.1f}")
    print(f"  {l:5.2f}  | {out[0]} | {out[1]}")

print("\n=== (4) Part A : bound on the effect of Delta L_self on a planet ===")
rho = 0.01 * MSUN / PC**3
c = 2.99792458e8; AU = 1.495978707e11
print(f"  rho_c <= 0.01 Msun/pc^3 = {rho:.3e} kg/m^3")
for nom, r in [("Terre", 1.0), ("Saturne", 9.58), ("Neptune", 30.1), ("100 UA", 100.0)]:
    R = r * AU
    gc = 4 * np.pi / 3 * G * rho * R                  # self-field of the condensate (uniform sphere), upper bound
    Phic = 2 * np.pi / 3 * G * rho * R**2             # self-potential (|Phi_c| at the centre, order of magnitude)
    eps = gc**2 / (8 * np.pi * G)                     # energy density of Delta L_self (lambda = 1)
    rho_eff = eps / c**2                              # equivalent mass density in T_mu_nu
    g_eff = 4 * np.pi / 3 * G * rho_eff * R           # acceleration that it would produce
    gsun = G * MSUN / R**2
    print(f"  {nom:8s} r = {r:6.2f} UA : g_c = {gc:.2e} m/s^2 (g_c/g_sol = {gc/gsun:.1e}) ; |Phi_c|/c^2 = {Phic/c**2:.1e} ; "
          f"|g_c|^2/8piG = {eps:.2e} J/m^3 = {rho_eff/rho:.1e} rho_c c^2 ; induced acceleration = {g_eff:.1e} m/s^2 ({g_eff/gsun:.1e} g_sol)")
