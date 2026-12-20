"""Dossier 1253 - verifier V - Q2/Q4: scan of the labelling rule (dust labelled after its n-th pericentre), birth z_b = 4.

For each rule: today's inventory N_lab and r_ex (law range), dust inside the domain, its price on the law
(Delta log g at 30 / 100 kpc), today's P/F for the self-similar wall, the minimum of P/F over z = 3 -> 0, and the
quasi-static compression equilibrium: the wall shrinks homologously by s until P s^-5 = F(s)
(trapped dust bouncing between centre and wall: adiabatic invariant v R = const, P ~ M v^2 / R^3 ~ R^-5)  [Ca].
Run: python3 -I -B v2c_rule_scan.py > v2c_rule_scan_out.txt
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1253/V')
sys.path.append('/home/claude/gkr/dossier_1250/V')
import numpy as np
from scipy.optimize import brentq
from lib1253 import run, build_mah, Interior, T0, TU_GYR, a_of_t, t_of_a
from lib1229 import G, PI0, KU, Ez, RHOCRIT0, OM, q_law
from lib1250 import path_terms

M0 = 1.3 * 1.2e12; MB = 6e10; EPS = (0.02, 0.4)
qlv = np.vectorize(q_law)
def g_law(gN): return gN + qlv(gN)

for kind in ["median", "mean"]:
    t_mah, M_mah = build_mah(M0, kind)
    def R200m(t):
        a = a_of_t(t); M = np.interp(t, t_mah, M_mah)
        return (3 * M / (4 * np.pi * 200 * OM * RHOCRIT0 / a**3))**(1 / 3)
    tb = float(t_of_a(0.2)); Nb = float(np.interp(tb, t_mah, M_mah)) - MB
    print(f"\n##### {kind} history (birth z_b = 4)")
    for (r0, w) in [(410, 300), (300, 300)]:
        for n in [2, 3, 4, 6, None]:
            wf = lambda t, x0=r0 / 360, xw=w / 360: (x0 * R200m(t), xw * R200m(t))
            out = run(M0=M0, kind=kind, nsh=2500, eps_spread=EPS, t_start=tb, interior=Interior(N=Nb, Mb=MB), wall=wf,
                      dt=2e-4, measure_from=tb, nsample=900, t_init=tb, r_label='wall', label_nper=n)
            ts = out['ts']; late = ts >= T0 - 1 / TU_GYR
            N = out['interior'].N; rex = out['interior'].rex
            P = out['P'][late].mean() / PI0
            Fk = {k: path_terms(r0, w, N=N, K=k * KU)['F'] for k in (0.125, 0.3, 0.42)}
            # history minimum of P/F (k = 0.3)
            rmin = []
            for zz in [3, 2, 1.5, 1, 0.5, 0.25]:
                i = np.argmin(abs(ts - t_of_a(1 / (1 + zz)))); j = slice(max(i - 20, 0), i + 20)
                rr0, ww = wf(ts[i])
                rmin.append(out['P'][j].mean() / PI0 / (path_terms(rr0, ww, N=out['Nlab'][i], K=0.3 * KU)['F'] + (Ez(zz)**2 - 1) / 2))
            # price on the law
            rb, Md = out['rbins'], out['Mdust_prof']
            dl = []
            for rr in (30, 100):
                gb = G * MB / (rr + 3)**2; md = np.interp(rr, rb, Md)
                dl.append(np.log10(g_law(gb + G * md / rr**2) / g_law(gb)))
            # compression equilibrium
            seq = {}
            for k in (0.125, 0.3):
                f = lambda s: P * s**-5 - path_terms(s * r0, s * w, N=N, K=k * KU)['F']
                try:
                    s_eq = brentq(f, 0.3, 1.0) if f(1.0) < 0 else brentq(f, 1.0, 3.0)
                except ValueError:
                    s_eq = np.nan
                seq[k] = s_eq
            lab = "none" if n is None else f"n={n}"
            print(f" wall {r0}+{w}, rule {lab:5s}: N_lab={N:.2e} (r_ex={rex:3.0f}) dust in domain={out['Mdust_in'][late].mean():.2e} "
                  f"dlog g(30,100)={dl[0]:+.3f},{dl[1]:+.3f} | P={P:.2f} P/F(0.125,0.3,0.42)="
                  + "/".join(f"{P/Fk[k]:.2f}" for k in (0.125, 0.3, 0.42))
                  + f" | min_z P/F(0.3)={min(rmin):.2f} | equilibrium wall: k=0.125 {seq[0.125]*r0:.0f}+{seq[0.125]*w:.0f}, "
                  f"k=0.3 {seq[0.3]*r0:.0f}+{seq[0.3]*w:.0f}")
