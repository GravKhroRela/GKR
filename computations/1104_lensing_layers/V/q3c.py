"""Q3c: where can the charge rest in equilibrium at the lambda of each state?  r_eq = first radius where the
equilibrium mass r^2 q_eq(lam(r), g_b)/G exceeds the domain inventory (M200 x 2, article-consistent r_ex).
Also lambda, q_eq/psi and V_eq/V_law at 150/200/250/300 kpc."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1104/V")
from q3 import *
from q3 import _M0
halo.M200_of_Mb = lambda m: 2.0 * _M0(m)
print("# state Mb rex(art) r_0.9 | r_eq(a) r_eq(b) | at 150/200/250/300: lam, q_eq(a)/psi, V_eq(a)/V_law ('-' = no rest state within inventory)")
for state in ("alt3", "alt1"):
    for Mb in MBS:
        h = halo.Halo(Mb); Minv = h.Mc_tot
        r, lam = np.load(f"lam_{state}_{Mb:.0e}_1.00.npy")[:2]
        rr = np.geomspace(5, r[-1], 600)
        out = {}
        for form in "ab":
            Meq = np.array([x**2 * q_eq(max(np.interp(x, r, lam), 1e-6), h.gb(x), form) / G for x in rr])
            Mlaw = h.Mlaw(rr)
            bad = np.where(Meq > np.minimum(Minv, 1e99))[0]
            out[form] = rr[bad[0]] if len(bad) else r[-1]
        s = f"{state} {Mb:.0e} {REX_ART[Mb]:5.0f} {r_below(r, lam, 0.9):6.1f} | {out['a']:6.1f} {out['b']:6.1f} |"
        for x in (150, 200, 250, 300):
            l = float(np.interp(x, r, lam, right=0.0)); gb = h.gb(x); psi = law_q(gb)[0]
            qa = q_eq(max(l, 1e-6), gb, "a")
            ok = x**2 * qa / G <= Minv
            s += f" {l:.2f},{qa / psi:.2f}," + (f"{np.sqrt((gb + qa) / (gb + psi)):.3f}" if ok else "-") + " "
        print(s)
