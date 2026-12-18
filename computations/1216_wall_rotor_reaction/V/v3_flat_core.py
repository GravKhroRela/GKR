"""1216 / V - Q3 (continued): physically consistent family. Where the charge sits, sig*^2 rho >> D + P_q
(20.7 D at r_ex for the law, more inside), so the u equation drives lam -> 1 there (local length
ell sqrt(D/S) <~ 25 kpc). Family: lam = 1 exactly for r < r0 (law charge), then a C^2 step to lam = 0 over a width w:
    u(r) = 1 - s((r - r0)/w),  s(t) = t^3 (10 - 15 t + 6 t^2) on [0,1].
Charge in exact cold equilibrium (as in v2), N = M_law(180 kpc). Prints F = Pi(1) + B + C - Jc and the required gain.
Also: rigorous lemma check  V'(G N / r^2) <= g_b(r) for all r >= r_ex  (no over-supported charge beyond r_ex => Jc <= 0
for walls lying beyond r_ex).
"""
import numpy as np
from scipy.integrate import simpson
from lib1216 import *
from v2_mw_required_P import bar, N, REX, charge_equilibrium


def step_fields(r, r0, w):
    t = np.clip((r - r0) / w, 0, 1)
    s = t**3 * (10 - 15 * t + 6 * t**2)
    sp = 30 * t**2 * (1 - t)**2 / w
    spp = 60 * t * (1 - t) * (1 - 2 * t) / w**2
    u = 1 - s
    return np.sin(np.pi * u / 2)**2, u, -sp, -spp


def run(r0, w):
    rmax = r0 + w + 3000
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, 60000), np.geomspace(r0 + w + 5, rmax, 3000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    lamp = lamu * up
    qeq, Meq = charge_equilibrium(r, lam, lamp)
    i_c = np.argmax(Meq >= N)
    mono = bool(np.all(np.diff(Meq[:i_c + 1]) > -1e-6 * N))
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2); rho[i_c:] = 0
    gb = bar.gb(r)
    B = simpson(2 * KU * up**2 / r, x=r)
    C = simpson((2 * q / r) * ((1 - lam) * dV(q) + (1 - lam)**2 * q) / FOURPIG, x=r) + U1(q[-1]) / FOURPIG
    Jc = simpson(rho * (dV(q) - gb), x=r)
    F = Pi(1.0) + B + C - Jc
    mid = (lam > 1e-6) & (lam < 1 - 1e-6)
    J = np.where(mid, dPi(lam) - SIGS**2 * rho + Pq(lam, q) - KU * (upp + 2 * up / r) / np.where(mid, lamu, 1.0), 0.0)
    FJ = simpson(-lamp * J, x=r)
    Rh = r0 + w / 2
    ih = np.argmin(np.abs(r - Rh))
    return dict(r0=r0, w=w, Rh=Rh, rc=r[i_c], qc=q[i_c] / A0, mono=mono, B=B, C=C, Jc=Jc, F=F, FJ=FJ, Jh=J[ih],
                q2h=q[ih]**2 / (2 * FOURPIG), Ustar=U1_star(gb[ih] + q[ih]) / FOURPIG, Vc=np.sqrt(r[i_c] * (gb[i_c] + q[i_c])))


if __name__ == "__main__":
    rr = np.linspace(REX, 3000, 20000)
    lem = np.max(dV(G * N / rr**2) - bar.gb(rr))
    print(f"lemma: max_(r>=r_ex) [V'(GN/r^2) - g_b(r)] = {lem:.3e} (km/s)^2/kpc  (<= 0: no charge can be over-supported beyond r_ex)")
    print("lemma inside: [V'(GN/r^2) - g_b]/g_b at r = 60,100,140,170 kpc:",
          ", ".join(f"{(dV(G*N/x**2)-bar.gb(x))/bar.gb(x):.2f}" for x in [60, 100, 140, 170]))
    print("\nUnits of D. lam = 1 for r < r0; R_h = r0 + w/2. Law V_f = %.0f km/s." % (G * 6e10 * A0)**0.25)
    print("   r0     w    R_h  | r_charge q_c/a0  V_c(edge) mono |  Pi(1)    B       C       Jc    |   F    intJ    <J>=F  | J(R_h) q^2/8piG(R_h) U*(g)/4piG(R_h)")
    rows = []
    for r0 in [60.0, 100.0, 140.0, 180.0, 250.0]:
        for w in [25.0, 100.0, 300.0, 600.0]:
            o = run(r0, w); rows.append(o)
            print(f" {r0:5.0f} {w:5.0f} {o['Rh']:5.0f}  |  {o['rc']:6.1f}  {o['qc']:.4f}   {o['Vc']:5.0f}    {str(o['mono'])[0]}   |"
                  f" {Pi(1)/D:5.2f} {o['B']/D:7.3f} {o['C']/D:7.3f} {o['Jc']/D:7.3f} | {o['F']/D:6.2f} {o['FJ']/D:6.2f}  {o['F']/D:6.2f}  |"
                  f" {o['Jh']/D:6.2f}   {o['q2h']/D:6.3f}     {o['Ustar']/D:6.3f}")
    good = [o for o in rows if o['Rh'] >= REX]
    print("\nwalls with R_h >= r_ex: min F = %.2f D, max F = %.2f D" % (min(o['F'] for o in good) / D, max(o['F'] for o in good) / D))
    print("all walls: min F = %.2f D (r0=%g, w=%g)" % min((o['F'] / D, o['r0'], o['w']) for o in rows))
