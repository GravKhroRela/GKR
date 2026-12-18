"""1219 / V - Q0, Q2, Q3(e) on the Milky Way family of 1216 (lam = 1 for r < r0, C^2 step of width w,
charge = law up to r_ex = 180 kpc, N = M_law(180); r0 >= r_ex so the wall is charge-free, where the 1216
identity and F_gen coincide).
  F_base = Pi(1) + B + C                    (missing gain, must be supplied: F_base + F_d + F_kappa = 0)
  Q0: F_kappa (cohesion v26/v27 with X = lam P_c, kappa = 0.1 kpc^2), split cross / quadratic / lam^3-bulk
  Q2: dipole forms Ghat = k (a0^2 l/4piG)(q/a0)^n, l = ELLK = sqrt(K_u/Pi0); required k = F_base / J_d(k=1)
  Q3(e): ripples of a thin wall (w = 25), modes l = 1, 2:  E2 ~ gamma (l(l+1)-2) + R^2 f'(R)
"""
import numpy as np
from lib1219 import *

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

def grid(r0, w):
    return np.unique(np.concatenate([np.linspace(r0, r0 + w, 40001), np.geomspace(r0 + w, 4e4, 4001)]))

def wall_terms(r0, w, e):
    r = grid(r0, w)
    lam, u, up, lamu, lp = step(r, r0, w)
    M = NMW * np.ones_like(r); Mp = np.zeros_like(r)
    ht, ig = identity_terms(e, r, u, up, M, Mp)
    return ht[0] - ht[-1] + trap(ig, r), r, lam, lp

EUNIT = A0**2 * ELLK / FOURPIG          # tension unit of the n-forms (k = 1)
P(f"constants: Pi0 = {PI0:.4e}  K_u = {KU:.4e}  l_K = sqrt(K_u/Pi0) = {ELLK:.1f} kpc  a0 = {A0:.1f}  N = {NMW:.4e}")
P(f"a0^2/4piG = {A0**2/FOURPIG/PI0:.1f} Pi0 ; gamma0 = sqrt(K_u Pi0) = {GAM0/PI0:.1f} Pi0 kpc ; tension unit a0^2 l_K/4piG = {EUNIT/PI0:.3e} Pi0 kpc\n")

fams = [(180.0, w) for w in (25., 100., 300., 600.)] + [(250.0, w) for w in (25., 100., 300., 600.)]
ns = [0.0, 0.5, 1.5, 2.0, 3.0]
res = {}
P("Q0 / base.  Units Pi0.  F_base = Pi(1)+B+C (1216: 76.37 17.31 4.44 1.83 / 54.54 12.69 3.60 1.63)")
P("   r0     w   R_h |  F_base  |  F_kappa total     cross        quad       bulk(lam^3) | kappa needed for F_kappa = -F_base")
for r0, w in fams:
    Fb, r, lam, lp = wall_terms(r0, w, e_base)
    fk = [wall_terms(r0, w, (lambda *x, i=i: e_kappa_parts(*x)[i]))[0] for i in range(3)]
    Fk = sum(fk)
    kn = -Fb / Fk * KAPPA if Fk < 0 else np.inf
    P(f" {r0:5.0f} {w:5.0f} {r0+w/2:5.0f} | {Fb/PI0:8.3f} | {Fk/PI0:+.3e}  {fk[0]/PI0:+.3e}  {fk[1]/PI0:+.3e}  {fk[2]/PI0:+.3e} | "
      + ("n/a (inward)" if not np.isfinite(kn) else f"{kn:.2e} kpc^2"))
    row = dict(Fb=Fb, Fk=Fk)
    q = G * NMW / r**2
    for n in ns:
        Gh = EUNIT * (q / A0)**n
        Fd1 = trap(2 * lp / r * (1 - n) * Gh, r)          # F_d for k = 1
        row[n] = -Fb / Fd1                                 # k required
    # U1-based form Ghat = k l_K U1(q)/4piG
    GU = ELLK * U1(q) / FOURPIG
    GUq = ELLK * (q + dV(q)) / FOURPIG
    row["U1"] = -Fb / trap(2 * lp / r * (GU - q * GUq), r)
    # dipole layer energy (n=2) at k_req and kinetic numbers for stability
    row["Ew2"] = trap(4 * np.pi * r**2 * row[2.0] * EUNIT * (q / A0)**2 * lp, r)
    row["gamma"] = trap(KU * step(r, r0, w)[2]**2, r)
    res[(r0, w)] = row

P("\nQ2.  Required coefficient k for Ghat = k (a0^2 l_K/4piG)(q/a0)^n   (sign: + = aligned layer, negative wall energy)")
P("   r0     w   R_h |" + "".join(f"   n={n:<4}  " for n in ns) + "|  U1-form  | |k| l (kpc), n=2 | q/a0 at R_h")
for (r0, w), row in res.items():
    qh = G * NMW / (r0 + w / 2)**2 / A0
    P(f" {r0:5.0f} {w:5.0f} {r0+w/2:5.0f} |" + "".join(f" {row[n]:+.3e} " for n in ns)
      + f"| {row['U1']:+.3e} | {abs(row[2.0])*ELLK:9.0f}       | {qh:.4f}")
P("   n = 1 (G ~ q): J_d = 0 identically -> no k can supply the gain (latent heat).")
P("   scaling with another length l: k(l) = k(l_K) * l_K / l ;  l_K/sqrt(kappa) = %.0f ; l_K/(c^2/a0) = %.1e"
  % (ELLK / np.sqrt(KAPPA), ELLK / (C_KMS**2 / A0)))

P("\nEnergy of the n=2 dipole layer at k_req (positive) vs latent heat of the domain sig*^2 N = %.3e:" % (SIGS**2 * NMW))
for (r0, w), row in res.items():
    P(f"   r0={r0:4.0f} w={w:4.0f}:  E_w = {row['Ew2']:.3e}  = {row['Ew2']/(SIGS**2*NMW):.2f} sig*^2 N")

P("\nQ3(e). Ripples of a thin wall (w = 25 kpc), modes l=1,2.  f(r) = Pi(1) + U1(q)/4piG - p_d(r) is the volume")
P("energy difference in/out; equilibrium 2 gamma/R + f(R) = 0 ; E2 coefficient = gamma(l(l+1)-2) + R^2 f'(R).")
P("The dipole term is a flux (int Ghat q_hat.dA): it adds NO tension, only the pressure p_d(r) = (2/r)(1-n)Ghat.")
for r0 in (180.0, 250.0):
    w = 25.0; row = res[(r0, w)]; Rh = r0 + w / 2
    for n in (2.0, 0.5):
        k = row[n]
        pd = lambda x: (2 / x) * (1 - n) * k * EUNIT * (G * NMW / x**2 / A0)**n
        f = lambda x: Pi(1.0) + U1(G * NMW / x**2) / FOURPIG - pd(x)
        h = 1e-3 * Rh
        fp = (f(Rh + h) - f(Rh - h)) / (2 * h)
        gam = row["gamma"]
        P(f"   r0={r0:.0f} n={n}: k={k:+.3e} gamma={gam/PI0:.0f} Pi0 kpc  p_d(R_h)={pd(Rh)/PI0:.1f} Pi0  R^2 f'={Rh**2*fp/PI0:+.3e}"
          f"  E2(l=1)={(Rh**2*fp)/PI0:+.3e}  E2(l=2)={(4*gam+Rh**2*fp)/PI0:+.3e}  [Pi0 kpc]")
        Ghs = k * EUNIT * (G * NMW / Rh**2 / A0)**n
        P(f"        scalar variant -Ghat|grad lam| (a true tension): gamma_eff = gamma - Ghat = {(gam - Ghs)/PI0:+.3e} Pi0 kpc"
          + ("  -> NEGATIVE: short ripples unstable" if gam - Ghs < 0 else "  (positive)"))

open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
