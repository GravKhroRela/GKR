"""1122 V -- Q3/Q4: a warm charge under FULL support in the Milky Way (McMillan 2017 baryons, from 1119 V/mw1119.py).
Jeans with full support: d(rho s^2)/dr = -rho [g_b - V'(q)]  ->  V'(q) = g_b - |grad P|/rho.
rho taken as the law density (perturbative); Delta log g = log10[(g_b+q)/(g_b+q_law)].
Also: sigma allowed for a 5 % deformation of g, and sigma with which baryons alone can hold the law density (q -> 0)."""
import sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, "/home/claude/gkr/dossier_1119/V")
import mw1119 as mw

B = mw.Baryons()
r = np.geomspace(0.05, 60, 600)
Vb2 = B.V2(r); dVb2 = B.dV2(r)
gb = Vb2 / r
rho, q = mw.rho_law(r, Vb2, dVb2)
g_law = gb + q
Vc = np.sqrt(g_law * r)
dlnrho = np.gradient(np.log(rho), np.log(r))

# sigma(r) of 1119 V (Jeans, case B), table values
tab_r = np.array([0.1, 0.5, 1.1, 1.6, 4.3, 5.1, 6.6, 11, 50])
tab_s = np.array([112, 165, 178, 179, 167, 162, 155, 144, 131])
def sig1119(x):
    return np.interp(np.log(x), np.log(tab_r), tab_s)

out = []
P = lambda *a: out.append(" ".join(str(x) for x in a))

def deform(sig):
    """sig: array of sigma(r). Returns q, dlogg (nan if V'(q)<0 required: no equilibrium)."""
    Pp = rho * sig ** 2
    gradP_over_rho = -np.gradient(Pp, r) / rho
    rhs = gb - gradP_over_rho
    qn = np.full_like(r, np.nan)
    ok = rhs > 0
    qn[ok] = mw.q_of_gb(rhs[ok])
    return qn, np.log10((gb + qn) / g_law), rhs

def sigma_for(frac):
    """isothermal-local sigma giving g = (1-frac) g_law (dln sigma/dr = 0 locally)."""
    qt = q - frac * g_law
    res = np.full_like(r, np.nan)
    ok = qt > 0
    need = gb[ok] - mw.Vp(qt[ok])                      # = |grad P|/rho = s^2 |dln rho/dr|
    res[ok] = np.sqrt(np.maximum(need, 0) * r[ok] / np.abs(dlnrho[ok]))
    return res

P("r[kpc]  Vbar  Vlaw   q/a0   gb/g  dlnrho  | s1119 s/V  dlogg(1119) | 0.3V: dlogg | s_5%  s_5%/V | s_max(q->0)/V")
q19, dl19, _ = deform(sig1119(r))
q03, dl03, _ = deform(0.3 * Vc)
s5 = sigma_for(0.05 * 1.0)   # 5 % in g  (log10 0.95 = -0.022)
smax = np.sqrt(gb * r / np.abs(dlnrho))
for x in (0.1, 0.3, 0.5, 1.0, 1.6, 3.0, 4.3, 5.1, 6.6, 8.2, 11, 20, 40):
    i = np.argmin(np.abs(r - x))
    P(f"{r[i]:6.2f} {np.sqrt(Vb2[i]):5.0f} {Vc[i]:5.0f}  {q[i]/mw.A0:.3f}  {gb[i]/g_law[i]:.2f}  {dlnrho[i]:6.2f}  | {sig1119(r[i]):4.0f} {sig1119(r[i])/Vc[i]:.2f}  {dl19[i]:+.3f} | {dl03[i]:+.4f} | {s5[i]:5.0f} {s5[i]/Vc[i]:.2f} | {smax[i]/Vc[i]:.2f}")
P("dlogg = nan : the pressure gradient exceeds g_b -> V'(q) would have to be < 0: no equilibrium with full support.")
P("5 % in g <-> dlogg = -0.022.")

# corotation summary
i = np.argmin(np.abs(r - 6.6))
P(f"\nCorotation 6.6 kpc: g_b={gb[i]:.0f}, q_law={q[i]:.0f}, g_law={g_law[i]:.0f} (km/s)^2/kpc; |grad P|/rho for 1119 sigma = {gb[i]-_[i] if False else (-np.gradient(rho*sig1119(r)**2, r)/rho)[i]:.0f}")
P(f"  sigma/V allowed for <=5% deformation: {s5[i]/Vc[i]:.2f};  sigma/V at which baryons alone hold the law density (q->0): {smax[i]/Vc[i]:.2f}")
P(f"  Vpp(q) at corotation = {mw.Vpp(q[i]):.2f}; at 0.1 kpc = {mw.Vpp(q[np.argmin(np.abs(r-0.1))]):.1f}")

# adiabatic compression of inherited / birth charge (J_r ~ sigma r)
P("\nAdiabatic upper bounds for the birth charge at corotation (sigma r = const):")
for s0, r0 in ((18, 10), (25, 13), (25, 20)):
    s = s0 * r0 / 6.6
    P(f"  sigma0={s0} km/s at r0={r0} kpc -> sigma(6.6)={s:.0f}, sigma/V={s/Vc[i]:.2f}")

open("out_center.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
