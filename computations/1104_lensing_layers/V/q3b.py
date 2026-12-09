"""Q3b: lensing circular velocity at 300 kpc for the lambda(300) of each charge state.
State lam(300) taken from the q1 runs (saved npy). Inventory from M200 x MF (MF=2 reproduces the article's r_ex).
If an equilibrium at rest exists with q_eq <= q_inventory: V_eq/V_law. Otherwise bounds: inherited M_c(<300)
(no redistribution) and the whole inventory inside 300 kpc."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1104/V")
from q3 import *
from q3 import _M0

r0 = 300.0
print("# state  Mb  lam(300) | q_eq/psi (a) (b) | q_inv/psi | V_eq/V_law (a) | V_inh/V_law  V_inv/V_law")
for state, fn, MF in [("NFW", "lam_nfw_{:.0e}_1.00.npy", 1.0), ("NFWx2", None, 2.0), ("loi->rex(art)", "lam_alt3_{:.0e}_1.00.npy", 2.0),
                      ("loi+herite", "lam_alt1_{:.0e}_1.00.npy", 2.0)]:
    halo.M200_of_Mb = (lambda f: (lambda m: f * _M0(m)))(MF)
    for Mb in MBS:
        h = halo.Halo(Mb)
        if fn is None:
            o, M = Q.build(h, "nfw"); f, lam = Q.lam_profile(o, KU); r = o.r
        else:
            r, lam = np.load(fn.format(Mb))[:2]
        l3 = float(np.interp(r0, r, lam, right=0.0))
        gb = h.gb(r0); psi = law_q(gb)[0]; qinv = G * h.Mc_tot / r0**2
        qa, qb = q_eq(l3, gb, "a"), q_eq(l3, gb, "b")
        Vl = np.sqrt(gb + psi)
        Va = np.sqrt(gb + qa) / Vl if qa <= qinv else np.nan
        Vinh = np.sqrt(gb + G * h.Mc(r0) / r0**2) / Vl
        Vinv = np.sqrt(gb + qinv) / Vl
        print(f"{state:14s} {Mb:.0e} {l3:.3f} | {qa / psi:7.2f} {qb / psi:7.2f} | {qinv / psi:5.2f} | {Va:6.3f} | {Vinh:.3f} {Vinv:.3f}")
