"""1216 / V - Q1: the unified radial balance and its checks.

Exact identity (derived in V_1216.md, section Q1), valid for ANY smooth u(r), M(r) on [r1, r2]:
  [K_u u'^2/2 - Pi(lam) + ((1-lam)V(q) + (1-lam)^2 q^2/2)/4piG]_{r1}^{r2}
     + B + C - Jc  =  int u' R_u dr - int rho R_M dr
  B  = 2 K_u int u'^2/r dr                          (curvature of the state field, author's R499)
  C  = int (2q/r)[(1-lam)V'(q) + (1-lam)^2 q]/4piG dr  (hoop stress of the UNSCREENED own field)
  Jc = int rho (V'(q) - g_b) dr                      (what an over-supported charge can return)
  R_u = K_u(u'' + 2u'/r) - lam_u phi_lam             (residual of the u equation)
  R_M = lam V'(q) - (1-lam)^2 q - g_b + sig*^2 lam'  (residual of the charge equation, force per unit mass)
For a stationary state (R_u = R_M = 0) the right side vanishes: that is the existence condition.

Checks:
 A. formulas (U1 vs article form; closed-form plane profile; ell, L90->10, tension of R498).
 B. the identity on random (non-solution) profiles: left = right to quadrature accuracy.
 C. thin-wall limit -> 1215 force  [V(q_L) + g_b(q_b-q_L)]/4piG + q_b^2/8piG + Pi(1) + (exact K_u term).
 D. author's limit (q -> 0, S and P constant) -> Delta Pi = 2 K_u int u'^2/r.
"""
import numpy as np
from scipy.integrate import quad, simpson
from lib1216 import *

rng = np.random.default_rng(1216)


def integ(y, r):
    return simpson(y, x=r)


def terms(r, lam, up, upp, M, gb, u=None):
    """all pieces of the identity on a grid (M given, rho and q derived)."""
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2)
    lamu = (np.pi / 2) * np.sin(np.pi * u) if u is not None else lam_u(lam)
    lamp = lamu * up
    B = integ(2 * KU * up**2 / r, r)
    C = integ((2 * q / r) * ((1 - lam) * dV(q) + (1 - lam)**2 * q) / FOURPIG, r)
    Jc = integ(rho * (dV(q) - gb), r)
    X = KU * up**2 / 2 - Pi(lam) + ((1 - lam) * V(q) + (1 - lam)**2 * q**2 / 2) / FOURPIG
    lhs = X[-1] - X[0] + B + C - Jc
    Ru = KU * (upp + 2 * up / r) - lamu * phi_l(lam, q, rho)
    RM = lam * dV(q) - (1 - lam)**2 * q - gb + SIGS**2 * lamp
    rhs = integ(up * Ru, r) - integ(rho * RM, r)
    return dict(B=B, C=C, Jc=Jc, X0=X[0], X1=X[-1], lhs=lhs, rhs=rhs, Ru=Ru, RM=RM, q=q, rho=rho)


if __name__ == "__main__":
    print("=== A. formula checks ===")
    p = np.linspace(1e-3, 0.999, 9) * A0
    print(f" units: D = {D:.4e} Msun(km/s)^2/kpc^3, K_u = {KU:.4e} Msun(km/s)^2/kpc, a0 = {A0:.1f} (km/s)^2/kpc, rhobar = {RHOBAR:.2f}")
    print(f" max |U1 - U1_article|/U1 = {np.max(np.abs(U1(p) / U1_article(p) - 1)):.2e};  U1(a0)/a0^2 = {U1(A0*(1-1e-15))/A0**2:.4f} (13/6 = {13/6:.4f})")
    pr = PlaneProfile(0.0 + 1e3, ELL)
    t = np.linspace(0.02, 0.98, 7); h = 1e-6
    dF = (pr._F(np.sqrt(1 + t + h)) - pr._F(np.sqrt(1 + t - h))) / (2 * h)
    print(f" closed-form antiderivative: max rel err of dF/dt vs sqrt(1+t)/(t(1-t)) = {np.max(np.abs(dF / (np.sqrt(1 + t) / (t * (1 - t))) - 1)):.1e}")
    z90 = np.interp(0.9, pr.xs[::-1], pr.z[::-1]); z10 = np.interp(0.1, pr.xs[::-1], pr.z[::-1])
    L = quad(lambda x: np.sqrt(1 + x) / (x * (1 - x)), 0.1, 0.9)[0] * ELL
    print(f" ell = {ELL:.2f} kpc, sqrt2 ell = {np.sqrt(2)*ELL:.2f} kpc, L90->10 = {z10 - z90:.2f} kpc (quad {L:.2f}; author 595.44)")
    gam = 2 * (np.sqrt(2) - 1) * np.sqrt(KU * D) / np.pi
    print(f" plane tension 2(sqrt2-1)sqrt(K_u D)/pi = {gam * J_PER_M3 * 3.0857e19:.3e} J/m^2 (author 9.80e6)")

    print("\n=== B. identity on random non-solution profiles (left = right) ===")
    bar = Hernquist(6e10, 3.0)
    for k in range(5):
        r = np.linspace(2.0, 900.0, 60001)
        Rw, w = rng.uniform(150, 400), rng.uniform(20, 120)
        a2 = rng.uniform(-0.15, 0.15)
        y = (r - Rw) / w; th = np.tanh(y); se2 = 1 - th**2
        f, fp, fpp = 0.5 * (1 - th), -0.5 * se2 / w, se2 * th / w**2
        g, gp, gpp = 1 + a2 * np.sin(r / 60.0), a2 * np.cos(r / 60.0) / 60.0, -a2 * np.sin(r / 60.0) / 3600.0
        u = 0.98 * f * g + 0.01
        up = 0.98 * (fp * g + f * gp); upp = 0.98 * (fpp * g + 2 * fp * gp + f * gpp)
        lam = np.sin(np.pi * u / 2)**2
        N = rng.uniform(3e11, 2e12); rc = rng.uniform(80, 300)
        M = N * (1 - np.exp(-(r / rc)**1.5)) + 0.0
        T = terms(r, lam, up, upp, M, bar.gb(r), u=u)
        print(f"  case {k}: Rw={Rw:5.0f} w={w:5.0f} N={N:.2e}  B={T['B']:.3e} C={T['C']:.3e} Jc={T['Jc']:.3e}  left={T['lhs']:+.6e}  right={T['rhs']:+.6e}  rel={(T['lhs']-T['rhs'])/max(abs(T['rhs']),abs(T['lhs'])):+.1e}")

    print("\n=== C. thin-wall limit vs 1215 (MW, law + edge pile inside a sharp wall at R) ===")
    N = 1.214e12
    for R in [100.0, 150.0]:
        for ell_w in [2.0, 0.5, 0.125]:
            prof = PlaneProfile(R, ell_w)
            r = np.concatenate([np.linspace(1.0, R - 40 * ell_w, 20001)[:-1], np.linspace(R - 40 * ell_w, R + 60 * ell_w, 40001)])
            lam, u, up, upp = prof.fields(r)
            # charge: law up to Rp, then pile rising to N over [Rp, Rp+wp], all inside lam ~ 1
            wp = 6 * ell_w; Rp = R - 25 * ell_w - wp
            gb = bar.gb(r)
            Ml = np.array([rr**2 * q_law(g) / G for rr, g in zip(r, gb)])
            sm = np.clip((r - Rp) / wp, 0, 1); sm = sm**2 * (3 - 2 * sm)
            MLp = np.interp(Rp, r, Ml)
            M = np.where(r < Rp, Ml, MLp + (N - MLp) * sm)
            T = terms(r, lam, up, upp, M, gb, u=u)
            # total inward pressure F = Pi(lam_1) - X0-correction + B + C(incl. tail) - Jc, tail = U1(q(r2))/4piG
            q2 = G * N / r[-1]**2
            F = -T['X0'] + T['B'] + T['C'] + U1(q2) / FOURPIG - T['Jc']
            Rb = Rp + wp; qb = G * N / Rb**2; gbR = bar.gb(Rb); qL = q_law(bar.gb(Rp))
            F1215 = (V(qL) + gbR * (qb - qL)) / FOURPIG + qb**2 / (2 * FOURPIG) + Pi(1.0) + T['B']
            print(f"  R={R:5.0f} wall ell={ell_w:5.2f}: F = {F:.5e}  1215 closed form (+exact K_u) = {F1215:.5e}  ratio = {F/F1215:.5f};"
                  f"  C = {T['C'] + U1(q2)/FOURPIG:.4e} vs U1(GN/R^2)/4piG = {U1(G*N/R**2)/FOURPIG:.4e};  Jc = {T['Jc']:.4e} vs [V(qb)-V(qL)-gb(qb-qL)]/4piG = {(V(qb)-V(qL)-gbR*(qb-qL))/FOURPIG:.4e}")

    print("\n=== D. author's limit: no own field (q = 0), S + J constant = D/2 ===")
    for Rh in [200.0, 400.0]:
        prof = PlaneProfile(Rh, ELL)
        r = np.linspace(0.5, Rh + 3000, 200001)
        lam, u, up, upp = prof.fields(r)
        B = integ(2 * KU * up**2 / r, r)
        lc = lam[0]
        dPi_ = integ(-np.gradient(lam, r) * (D / 2 - dPi(lam)), r)   # int_0^{x_c} [S - P - D/(1+x)^2] dx
        print(f"  R_half={Rh:5.0f}: x_c = {lc:.4f}; Delta Pi (S-P = D/2) = {dPi_/D:+.4f} D (<= 0 : author) ; 2K_u int u'^2/r = {B/D:.4f} D (> 0) -> no sphere")
