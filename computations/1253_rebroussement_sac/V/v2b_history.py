"""Dossier 1253 - verifier V - Q2 (history): can the trapped-dust pressure hold the wall from the domain's birth?

Domain born at z_b = 4 (v27: a Milky-Way progenitor polarises at z >~ 3.5-7).  Wall self-similar with R200m(t)
(r0, w today given), labelled inventory = mass collapsed before z_b plus shells inside the wall at z_b.
Two labelling rules after birth:
  'none'  : the action as written (N_k conserved, rule 3 off): every later arrival stays unlabelled dust;
  "3''"   : a later arrival takes the label after its 2nd pericentre (posited; Deason+2020 inner caustic).
P(t) (push of the dust) against F(t) = Pi0(z)/2 + B + C of the wall at time t (K_u = k K_u,v27), units Pi0 today.
Run: python3 -I -B v2b_history.py > v2b_history_out.txt
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1253/V')
sys.path.append('/home/claude/gkr/dossier_1250/V')
import numpy as np
from lib1253 import run, build_mah, Interior, T0, TU_GYR, a_of_t, t_of_a
from lib1229 import G, PI0, KU, Ez, RHOCRIT0, OM
from lib1250 import path_terms

M0 = 1.3 * 1.2e12; MB = 6e10; EPS = (0.02, 0.4)

for kind in ["median", "mean"]:
    t_mah, M_mah = build_mah(M0, kind)
    def R200m(t):
        a = a_of_t(t); M = np.interp(t, t_mah, M_mah)
        return (3 * M / (4 * np.pi * 200 * OM * RHOCRIT0 / a**3))**(1 / 3)
    zb = 4.0; tb = float(t_of_a(1 / (1 + zb)))
    Mb_lab = max(float(np.interp(tb, t_mah, M_mah)) - MB, 1e9)
    print(f"\n##### {kind} history: M_h(z=4) = {np.interp(tb, t_mah, M_mah):.2e}, R200m(z=4) = {R200m(tb):.0f} kpc, "
          f"R200m(0) = {R200m(T0):.0f} kpc")
    for rule in ["none", "3''"]:
        for (r0, w, s) in [(300, 300, 0.7), (300, 300, 1.0), (410, 300, 0.7), (410, 300, 1.0)]:
            x0, xw = s * r0 / 360.0, s * w / 360.0
            wf = lambda t, x0=x0, xw=xw: (x0 * R200m(t), xw * R200m(t))
            inter = Interior(N=Mb_lab, Mb=MB)
            out = run(M0=M0, kind=kind, nsh=2500, eps_spread=EPS, t_start=tb, interior=inter, wall=wf, dt=2e-4,
                      measure_from=tb, nsample=1200, t_init=tb, r_label='wall',
                      label_nper=(2 if rule == "3''" else None))
            ts = out['ts']
            print(f" rule {rule:4s} wall today {s*r0:.0f}+{s*w:.0f}: N_lab(birth) = {Mb_lab + out['M_labelled_extra']:.2e}, "
                  f"N_lab(today) = {out['interior'].N:.2e} (r_ex = {out['interior'].rex:.0f} kpc)")
            line = []
            for zz in [3.0, 2.0, 1.5, 1.0, 0.5, 0.25, 0.0]:
                tg = min(float(t_of_a(1 / (1 + zz))), T0 - 0.02)
                i = np.argmin(abs(ts - tg)); j = slice(max(i - 20, 0), i + 20)
                rr0, ww = wf(ts[i])
                N_t = out['Nlab'][i]
                Fk = [path_terms(rr0, ww, N=N_t, K=k * KU)['F'] + (Ez(zz)**2 - 1) * 0.5 for k in (0.125, 0.3)]
                P = out['P'][j].mean() / PI0
                line.append(f"z={zz:4.2f} wall {rr0:4.0f}+{ww:3.0f} N={N_t:.1e} P={P:5.2f} F={Fk[0]:5.2f}/{Fk[1]:5.2f} "
                            f"P/F={P/Fk[0]:.2f}/{P/Fk[1]:.2f}")
            print("    " + "\n    ".join(line))
