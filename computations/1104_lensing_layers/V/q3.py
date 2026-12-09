"""Q3: static equilibrium of a charge at rest at partial lambda, and the lensing circular velocity.

Parametrise the rotor response by y:  p = B D(y),  U1'(p) = B(2y - D(y)),  B = 6 a0,  D(y) = y(sqrt(1+9y^2) - 3y).
Force balance on the charge at rest (per unit mass, radial), charge field q = G M_c(<r)/r^2:
 (a) support from the article's own U_lam(lam q) = lam U1(q) + lam(1-lam) q^2/2 (same energy as the selection
     energy used for lambda):  g_b + q = lam U1'(q) + lam(1-lam) q   <=>  2 lam y - (1+lam^2) D(y) = g_b/B,  q = B D
 (b) protocol form:            g_b + q = lam U1'(lam q)            <=>  lam(2y - D) - D/lam = g_b/B,      q = B D/lam
Stable root = the rising branch (largest root).  lam = 1 gives the law in both forms.
"""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1104/V")
import q1 as Q
from q1 import *
import halo

Bc = 6 * A0
Dt = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)


def q_eq(lam, gb, form="a"):
    """charge field at static equilibrium (np.inf if none with q <= a0 range)."""
    if lam <= 1e-6:
        return np.inf
    if form == "a":
        h = lambda y: 2 * lam * y - (1 + lam**2) * Dt(y) - gb / Bc
        conv = lambda y: Bc * Dt(y)
    else:
        h = lambda y: lam * (2 * y - Dt(y)) - Dt(y) / lam - gb / Bc
        conv = lambda y: Bc * Dt(y) / lam
    hi = 1e-6
    while h(hi) < 0:
        hi *= 2
        if hi > 1e12:
            return np.inf
    # largest root: h<0 just below, h>0 above (h is eventually increasing)
    ys = np.geomspace(1e-9, hi, 4000)
    v = h(ys)
    i = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
    if len(i) == 0:
        y = brentq(h, 1e-12, hi)
    else:
        y = brentq(h, ys[i[-1]], ys[i[-1] + 1], xtol=1e-14)
    return conv(y)


def table_300(r0=300.0):
    print(f"# field at r={r0} kpc vs lambda: q_eq/psi_ph(g_b) (forms a, b); lambda_min such that r^2 q_eq/G <= M_inventory")
    lams = [1.0, 0.95, 0.9, 0.8, 0.7, 0.5, 0.3]
    for MF in (1.0, 2.0):
        halo.M200_of_Mb = (lambda f: (lambda Mb: f * _M0(Mb)))(MF)
        for Mb in MBS:
            h = halo.Halo(Mb)
            gb = h.gb(r0); psi = law_q(gb)[0]
            qinv = G * h.Mc_tot / r0**2
            s = f"M200x{MF:.0f} {Mb:.0e} gb/a0={gb / A0:.2e} psi/a0={psi / A0:.3f} q_inv/psi={qinv / psi:.2f} |"
            for form in "ab":
                s += f" {form}:" + " ".join(f"{q_eq(l, gb, form) / psi:.2f}" for l in lams)
                lmin = brentq(lambda l: q_eq(l, gb, form) - qinv, 1e-3, 1.0) if qinv < q_eq(1e-3, gb, form) and qinv > psi else (0.0 if qinv >= q_eq(1e-3, gb, form) else np.nan)
                s += f" lam_min={lmin:.3f} |"
            print(s)
    print(f"# lambdas: {lams}")


def selfcons(Mb, MF=1.0, form="a", K=None, nit=30, n=700, start="law"):
    """Iterate: law/equilibrium charge up to the depletion radius (wall there), lambda from u-minimisation,
    new equilibrium mass M_eq(r) = r^2 q_eq(lam(r), g_b)/G, new depletion where M_eq reaches the inventory."""
    K = KU if K is None else K
    halo.M200_of_Mb = (lambda f: (lambda m: f * _M0(m)))(MF)
    h = halo.Halo(Mb)
    Minv = h.Mc_tot
    R = h.rex()[0] if start == "law" else h.Rw
    r = np.concatenate([[0.0], np.geomspace(1e-3, R, n)])
    if start == "law":
        M = np.concatenate([[0.0], h.Mlaw(r[1:])])
    else:
        M = np.concatenate([[0.0], h.Mc(r[1:])])
    hist = []
    for it in range(nit):
        rho = np.gradient(M, r) / (4 * np.pi * np.maximum(r, 1e-3)**2); rho[0] = rho[1]
        q = np.zeros_like(r); q[1:] = G * M[1:] / r[1:]**2
        o = Obj(r, rho, q, "", relaxed=True)
        f, lam = lam_profile(o, K)
        r9 = r_below(r, lam, 0.9)
        # equilibrium mass on a fine radial grid from the lambda profile
        rr = np.geomspace(1.0, R, 400)
        ll = np.interp(rr, r, lam)
        Meq = np.array([x**2 * q_eq(l, h.gb(x), form) / G for x, l in zip(rr, ll)])
        Meq = np.maximum.accumulate(np.where(np.isfinite(Meq), Meq, np.inf))
        Mtot300 = min(np.interp(300, rr, Meq, right=np.inf), Minv) if 300 <= R else Minv
        hist.append((it, R, r9, np.interp(300, r, lam, right=0.0), Mtot300))
        j = np.where(Meq >= Minv)[0]
        Rn = rr[j[0]] if len(j) else R
        if j.size and j[0] > 0:
            Rn = np.interp(Minv, Meq[j[0] - 1:j[0] + 1], rr[j[0] - 1:j[0] + 1])
        if abs(Rn - R) / R < 1e-3:
            break
        R = Rn
        r = np.concatenate([[0.0], np.geomspace(1e-3, R, n)])
        Mi = np.interp(r[1:], rr, np.minimum(Meq, Minv), left=0)
        inner = r[1:] < rr[0]
        Mi[inner] = h.Mlaw(r[1:][inner])
        M = np.concatenate([[0.0], Mi]); M[-1] = Minv
    return h, hist, R, Minv


_M0 = halo.M200_of_Mb

if __name__ == "__main__":
    what = sys.argv[1]
    if what == "table":
        table_300()
    else:
        form = sys.argv[2] if len(sys.argv) > 2 else "a"
        MF = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
        kf = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
        print(f"# self-consistent law/equilibrium charge, form {form}, M200 x {MF}, K = {kf} K_u")
        print("# Mb  rex(lam=1)  R_final  r_0.9  lam(300)  V_lens(300)/V_law(300)  V_lens(300)/V_art(300)  iterations")
        for Mb in MBS:
            h, hist, R, Minv = selfcons(Mb, MF, form, KU * kf)
            rexA = h.rex()[0]
            gb300 = h.gb(300.0)
            Mlaw300 = h.Mlaw(300.0)[0]
            Vlaw = np.sqrt(G * (h.Mbar(300.0) + Mlaw300) / 300)                      # pure law
            Vart = np.sqrt(G * (h.Mbar(300.0) + min(Mlaw300, Minv)) / 300)            # law up to depletion
            Vnew = np.sqrt(G * (h.Mbar(300.0) + hist[-1][4]) / 300)
            it, Rl, r9, l300, M300 = hist[-1]
            print(f"{Mb:.0e} {rexA:7.1f} {R:7.1f} {r9:7.1f} {l300:.3f}  {Vnew / Vlaw:.3f}  {Vnew / Vart:.3f}  {len(hist)}"
                  f"   [Vlaw={Vlaw:.1f} Vart={Vart:.1f} Vnew={Vnew:.1f} km/s]", flush=True)
            for row in hist[:4] + hist[-1:]:
                print("    it=%d R=%.1f r09=%.1f lam300=%.3f M300=%.3e" % row)
