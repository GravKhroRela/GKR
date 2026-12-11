"""Dossier 1129, verifier V: per-orbit gain per cycle vs per-orbit need.
Orbits of energy E = Phi1(r_E) (r_E = apocentre of the circular-like family), L drawn
isotropically (L^2 uniform below L_circ^2 -> uniform in L^2 for isotropic DF at fixed E,
approximately).  Gain per cycle: (a) impulsive out + impulsive return after phase mixing,
(b) impulsive out + adiabatic return.  Need: Phi1(r') - Phi1(r_E) with r' the radius
enclosing the same charge mass in the cored profile M_NFW tanh(r/r_c), r_c = 14 kpc.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq
from m1129 import Model, Hern, turning_points, orbit_avg
from a1129 import rguess

out = []
def P(s=''):
    print(s); out.append(s)

P('# V1129 per-orbit gain vs need (r_c = 14 kpc), charge potential frozen')
P('| M200 | M_g | r_E [kpc] | gain/cycle (a) [(km/s)^2] | gain/cycle (b) | need | N_cyc (a) | N_cyc (b) |')
P('|---|---|---|---|---|---|---|---|')
rng = np.random.default_rng(7)
for M200 in [1e15, 4e14]:
    for Mg in [1e10, 5e10, 1e11]:
        m1 = Model(M200, Mg=Mg); phi1 = m1.phi
        gas = Hern(Mg, 5.0)
        phi2 = lambda r: phi1(r) - gas.phi(r)
        dphi = lambda r: -gas.phi(r)
        h = m1.h
        for rE in [2.0, 5.0, 10.0]:
            n = 200
            E = np.full(n, phi1(rE))
            # L_circ(E): circular orbit with energy E
            def ecirc(r):
                dr = 1e-4 * r
                g = (phi1(r + dr) - phi1(r - dr)) / (2 * dr)
                return phi1(r) + 0.5 * r * g - phi1(rE)
            rc_ = brentq(ecirc, 1e-4, rE)
            dr = 1e-4 * rc_
            Lc = np.sqrt(rc_ ** 3 * (phi1(rc_ + dr) - phi1(rc_ - dr)) / (2 * dr))
            L = Lc * np.sqrt(rng.random(n)) * 0.999
            r0 = np.full(n, rc_)
            rp1, ra1 = turning_points(phi1, E, L, r0)
            K = 24
            th = (np.arange(K) + 0.5) / K * np.pi
            cc = 0.5 * (ra1 + rp1)[:, None]; dd = 0.5 * (ra1 - rp1)[:, None]
            rk = cc - dd * np.cos(th)[None, :]
            vr2 = 2 * (E[:, None] - phi1(rk)) - (L[:, None] / rk) ** 2
            wt = dd * np.sin(th)[None, :] / np.sqrt(np.clip(vr2, 1e-30, None)); wt /= wt.sum(1, keepdims=True)
            Ef = np.repeat(E, K); Lf = np.repeat(L, K); rf = rk.ravel(); wf = wt.ravel()
            E2 = Ef + dphi(rf)
            rp, ra = turning_points(phi2, E2, Lf, rf)
            Jr2, _, avg2 = orbit_avg(phi2, E2, Lf, rp, ra, dphi)
            Ea = E2 - avg2
            lo = Ef - 0.3 * np.abs(Ef); hi = E2.copy()
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                r_in = rguess(phi1, mid, Lf, rf); ok = r_in > 0
                rpa, raa = turning_points(phi1, mid, Lf, np.where(ok, r_in, 1.0))
                J1, _, _ = orbit_avg(phi1, mid, Lf, rpa, raa)
                J1 = np.where(ok, J1, 0.0); big = J1 > Jr2
                hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
            Eb = 0.5 * (lo + hi)
            ga = np.mean(((Ea - Ef) * wf).reshape(n, K).sum(1))
            gb = np.mean(((Eb - Ef) * wf).reshape(n, K).sum(1))
            Mt = h.M(rE)
            rp_ = brentq(lambda r: h.M(r) * np.tanh(r / 14.0) - Mt, rE, 1e3)
            need = phi1(rp_) - phi1(rE)
            P('| %.0e | %.0e | %g | %.3e | %.3e | %.3e (r: %g -> %.1f kpc) | %.0f | %.0f |' % (
                M200, Mg, rE, ga, gb, need, rE, rp_, need / ga, need / gb))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_analytic2.txt'), 'w').write('\n'.join(out) + '\n')
