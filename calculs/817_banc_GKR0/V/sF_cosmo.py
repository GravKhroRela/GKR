"""817-V partie F : fraction de volume Q = int phi(M*) (4pi/3) R_eq^3 dlog M*, M* in [1e8 ; 10^11,5],
Baldry+12 (double Schechter, H0 = 70) converti a h = 0,674 ; halo = relation de E (M200(M_b), c_DM) ;
M_b = M* (variante 1,5 M*) ; l_w = 100 pc ; delta in {1 ; 10}. Croissance : dsigma8/sigma8 = min(Q,1) x 0,0745."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *

HERE = os.path.dirname(os.path.abspath(__file__))
rel = np.load(os.path.join(HERE, 'relation_E.npz'))
a, b = float(rel['a']), float(rel['b'])

hc = h / 0.70
Mst = 10**10.66 / hc**2                    # masses en h^-2
ph1, ph2 = 3.96e-3 * hc**3, 0.79e-3 * hc**3 # densites en h^3
a1, a2 = -0.35, -1.47


def phi_dex(M):
    """dn/dlog10 M = ln10 x M phi(M) = ln10 e^{-x}[phi1 x^{a1+1} + phi2 x^{a2+1}]"""
    x = M / Mst
    return np.log(10) * np.exp(-x) * (ph1 * x**(a1 + 1) + ph2 * x**(a2 + 1))


def Req(Mb, M200, delta, lw=100.0):
    c = 10**logc_DM(M200)
    t = tenue(lambda R: G * Mb * MSUN / R**2, lambda R: Mc_halo(R, M200, c, delta), 3 * RM(Mb), 30 * R200_of(M200), lw)
    return t


def Qint(fac, delta, step=0.025, halo='rel', lw=100.0):
    lgs = np.arange(8.0, 11.5 + 1e-9, step)
    w = np.full(lgs.size, step); w[0] = w[-1] = step / 2
    req = np.zeros(lgs.size); marg = np.zeros(lgs.size)
    for i, l in enumerate(lgs):
        Mb = fac * 10**l
        M200 = 10**(a + b * np.log10(Mb)) if halo == 'rel' else moster_M200(10**l)
        t = Req(Mb, M200, delta, lw)
        req[i] = t['R_eq'] / MPC; marg[i] = t['marge_max']
    integ = phi_dex(10**lgs) * 4 * np.pi / 3 * req**3
    return np.sum(w * integ), lgs, req, marg, integ


if __name__ == '__main__':
    print(f"Relation de E : log M200 = {a:.4f} + {b:.4f} log M_b")
    print(f"Baldry 2012 a h = 0,674 : M* = 10^{np.log10(Mst):.4f} Msun ; phi1 = {ph1:.4e} ; phi2 = {ph2:.4e} Mpc^-3")
    lg = np.arange(8, 11.5 + 1e-9, 0.025); w = np.full(lg.size, 0.025); w[0] = w[-1] = 0.0125
    print(f"densite de galaxies sur [1e8 ; 10^11,5] : {np.sum(w * phi_dex(10**lg)):.4e} Mpc^-3")
    res = {}
    for fac in (1.0, 1.5):
        for d in (1, 10):
            q, lgs, req, marg, integ = Qint(fac, d)
            res[(fac, d)] = q
            ok = req > 0
            ds = min(q, 1) * 0.0745
            print(f"\nM_b = {fac} M*, delta = {d} : Q = {q:.4e} ; dsigma8/sigma8 = {ds:.2e} ; masses qui tiennent : {ok.sum()}/{len(ok)}"
                  + (f" (log M* de {lgs[ok].min():.3f} a {lgs[ok].max():.3f})" if ok.any() else ""))
            for l in [8, 8.5, 9, 9.5, 10, 10.5, 10.75, 11, 11.25, 11.5]:
                i = int(np.argmin(abs(lgs - l)))
                print(f"   log M* = {lgs[i]:6.3f} : marge max = {marg[i]:6.3f} ; R_eq = {req[i]*1e3:8.1f} kpc")
    q1 = res[(1.0, 1)]
    print(f"\nCRITERE F (delta = 1, M_b = M*) : Q = {q1:.3e} < 0,1 et dsigma8/sigma8 = {min(q1,1)*0.0745:.2e} <= 0,02 -> "
          f"{'SATISFAIT' if (q1 < 0.1 and min(q1, 1) * 0.0745 <= 0.02) else 'NON SATISFAIT'}")
    # information : sans tension, l_w = 30 pc, halo Moster
    for lab, kw in [("INFO l_w = 30 pc", dict(lw=30.0)), ("INFO l_w -> 0", dict(lw=1e-6)), ("INFO halo Moster", dict(halo='moster'))]:
        q, lgs, req, marg, integ = Qint(1.0, 1, step=0.05, **kw)
        print(f"{lab} (M_b = M*, delta = 1, pas 0,05) : Q = {q:.4e} ; masses qui tiennent {np.sum(req>0)}/{len(req)}")
    # convergence
    q, *_ = Qint(1.0, 1, step=0.0125)
    print(f"Convergence (pas 0,0125 dex) : Q(delta=1, M_b=M*) = {q:.4e}")
