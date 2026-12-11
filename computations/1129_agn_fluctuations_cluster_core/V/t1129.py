"""Dossier 1129, verifier V: test-particle check of the per-cycle energy gain
(frozen charge potential, no self-gravity of the response).
Cycle: M_g -> 0 in 1 Myr, held at 0 for t_away, back linearly in t_ret, then held
at M_g until the end of the period P = 0.3 Gyr.  Energies measured in Phi1 (gas
present) at the start of each period.
usage: python3 -I t1129.py M200 Mg t_away t_ret ncyc"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from m1129 import G, TU_GYR, Model, Hern, sample_kept

M200, Mg, t_away, t_ret, ncyc = map(float, sys.argv[1:6]); ncyc = int(ncyc)
P = 0.3; TOUT = 0.001
rng = np.random.default_rng(5)
mod = Model(M200, Mg=Mg)
r, vr, vt, m, ecut, _ = sample_kept(mod, 60.0, 20000, rng, wexp=0.0)
gas = Hern(1.0, 5.0)
x = np.stack([r, np.zeros_like(r)], 1); v = np.stack([vr, vt], 1)


def mg(t):
    ph = t % P
    if ph < TOUT:
        return Mg * (1 - ph / TOUT)
    ph -= TOUT
    if ph < t_away:
        return 0.0
    ph -= t_away
    if ph < t_ret:
        return Mg * ph / t_ret
    return Mg


def acc(x, t):
    rr = np.sqrt((x ** 2).sum(1))
    Mt = mod.h.M(rr) + mod.b.M(rr) + mg(t) * gas.M(rr)
    return -(G * Mt / rr ** 3)[:, None] * x


def energy(x, v):
    rr = np.sqrt((x ** 2).sum(1))
    return 0.5 * (v ** 2).sum(1) + mod.phi(rr)


dt = 0.125e-3 / TU_GYR
nper = int(round(P / (0.125e-3)))
E0 = energy(x, v)
rE = np.exp(np.interp(-E0, mod.eps, mod.lrE))     # radius where Psi = -E0 (apocentre scale)
a = acc(x, 0.0)
res = []
for c in range(ncyc):
    for i in range(nper):
        t = (c * nper + i) * 0.125e-3
        v += 0.5 * dt * a; x += dt * v
        a = acc(x, t + 0.125e-3); v += 0.5 * dt * a
    res.append(energy(x, v) - E0)
dE = np.array(res)
print('M200=%.0e Mg=%.0e t_away=%g t_ret=%g: mean dE per cycle [(km/s)^2] by r_E bin (fit of mean dE vs cycle)' % (M200, Mg, t_away, t_ret))
for lo, hi in [(1, 3), (3, 7), (7, 14), (14, 30)]:
    s = (rE >= lo) & (rE < hi)
    mean = dE[:, s].mean(1)
    slope = np.polyfit(np.arange(1, ncyc + 1), mean, 1)[0]
    print('  r_E %g-%g kpc (n=%d): per-cycle %.3e ; after cycle 1 %.3e ; rms spread at end %.3e' % (lo, hi, s.sum(), slope, mean[0], dE[-1, s].std()))
# control: gas never moves -> integration error
