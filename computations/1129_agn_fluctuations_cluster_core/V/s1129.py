"""Dossier 1129, verifier V: spherical self-gravitating shell code.

Charge = FCH*NFW sampled from its isotropic Eddington DF in the potential
charge + static Hernquist BCG + central Hernquist gas (M_g, a_g = 5 kpc).
Particles bound inside rcut are live shells; the rest of the charge (less bound
than psi(rcut)) is a static mass profile.  Shells move in their orbital plane
(2D Cartesian leapfrog, KDK, global step) under g = G M(<r)/r^2 where M(<r)
counts the live shells inside r (half the shell's own mass), the static charge,
the BCG and the instantaneous gas mass.  Gas cycle: M_g -> 0 linearly in 1 Myr,
back to M_g linearly in t_ret, period P.  t_ret = 0 means control (constant M_g).

usage: python3 -I s1129.py M200 Mg tret ncyc N dt_Myr seed out.npz [wexp] [t_away]
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from m1129 import G, TU_GYR, Model, Hern, sample_kept

P_GYR = 0.3
T_OUT = 0.001       # expulsion duration [Gyr]
T0 = 0.05           # time of first expulsion [Gyr]
T_RELAX = 0.3       # gas held at M_g after the last cycle [Gyr]
NSTACK = 12         # snapshots stacked during the relaxation window
RCUT = 150.0


T_AWAY = 0.0        # optional hold at zero gas before the return (argv[10])


def gas_mass(t, Mg, tret, ncyc):
    """t in Gyr."""
    if tret <= 0:
        return Mg
    tt = t - T0
    if tt < 0 or tt >= ncyc * P_GYR:
        return Mg
    ph = tt % P_GYR
    tr = min(tret, P_GYR - T_OUT)
    if ph < T_OUT:
        return Mg * (1 - ph / T_OUT)
    if ph < T_OUT + T_AWAY:
        return 0.0
    tr = min(tr, P_GYR - T_OUT - T_AWAY)
    if ph < T_OUT + T_AWAY + tr:
        return Mg * (ph - T_OUT - T_AWAY) / tr
    return Mg


def main():
    M200, Mg, tret = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    ncyc, N = int(sys.argv[4]), int(sys.argv[5])
    dt_myr, seed, out = float(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
    wexp = float(sys.argv[9]) if len(sys.argv) > 9 else 0.5
    global T_AWAY
    T_AWAY = float(sys.argv[10]) if len(sys.argv) > 10 else 0.0
    rng = np.random.default_rng(seed)
    mod = Model(M200, Mg=Mg)
    r, vr, vt, m, ecut, (rgk, Mk) = sample_kept(mod, RCUT, N, rng, wexp=wexp, r0w=3.0)
    # static charge: total charge minus kept
    lrg = np.log(rgk)
    Mstat = mod.h.M(rgk) - Mk
    Mstat = np.maximum.accumulate(np.clip(Mstat, 0, None))
    Mstat_out = lambda rr: np.interp(np.log(rr), lrg, Mstat, left=0.0, right=np.nan)
    def Mstatic(rr):
        x = np.interp(np.log(np.clip(rr, rgk[0], None)), lrg, Mstat)
        beyond = rr > rgk[-1]
        if np.any(beyond):
            x = np.where(beyond, mod.h.M(rr) - Mk[-1], x)
        return x
    bcg, gas = mod.b, Hern(1.0, 5.0)
    # 2D state
    x = np.stack([r, np.zeros_like(r)], 1)
    v = np.stack([vr, vt], 1)
    dt = dt_myr * 1e-3 / TU_GYR
    t_end = T0 + ncyc * P_GYR * (tret > 0) + T_RELAX + (0.0 if tret > 0 else ncyc * P_GYR)
    nstep = int(np.ceil(t_end / (dt * TU_GYR)))

    def accel(x, t):
        rr = np.sqrt((x ** 2).sum(1))
        o = np.argsort(rr)
        cm = np.empty_like(rr)
        cm[o] = np.cumsum(m[o]) - 0.5 * m[o]
        Mg_t = gas_mass(t, Mg, tret, ncyc)
        Mt = cm + Mstatic(rr) + bcg.M(rr) + Mg_t * gas.M(rr)
        g = G * Mt / np.maximum(rr, 1e-6) ** 3
        return -g[:, None] * x, rr

    rgrid = np.array([1, 2, 3, 5, 7, 10, 14, 20, 30, 50, 70, 100.])
    snaps_t, snaps_M = [], []
    stack_r = []
    a, rr = accel(x, 0.0)
    t0w = time.time()
    t_stack0 = t_end - T_RELAX
    stack_times = t_stack0 + (np.arange(NSTACK) + 1) * T_RELAX / NSTACK - 1e-9
    k_stack = 0
    next_snap = T0 - 1e-9
    for i in range(nstep):
        t = i * dt * TU_GYR
        if t >= next_snap:
            rs_ = np.sort(rr); ms_ = m[np.argsort(rr)]
            cm = np.cumsum(ms_)
            snaps_t.append(t)
            snaps_M.append(np.interp(rgrid, rs_, cm) + Mstatic(rgrid))
            next_snap += P_GYR
        if k_stack < NSTACK and t >= stack_times[k_stack]:
            stack_r.append(rr.copy())
            k_stack += 1
        v += 0.5 * dt * a
        x += dt * v
        a, rr = accel(x, (i + 1) * dt * TU_GYR)
        v += 0.5 * dt * a
    while k_stack < NSTACK:
        stack_r.append(rr.copy()); k_stack += 1
    # mean gas mass over the cycling phase
    tt = np.linspace(T0, T0 + ncyc * P_GYR, 200001)[:-1]
    Mg_mean = np.mean([gas_mass(s, Mg, tret, ncyc) for s in tt[::50]])
    np.savez(out, M200=M200, Mg=Mg, tret=tret, ncyc=ncyc, N=N, dt_myr=dt_myr, seed=seed,
             m=m, stack_r=np.array(stack_r), rgk=rgk, Mstat=Mstat, snaps_t=np.array(snaps_t),
             snaps_M=np.array(snaps_M), rgrid=rgrid, t_away=T_AWAY, Mg_mean=Mg_mean, wall=time.time() - t0w,
             t_end=t_end)
    print('%s done: %d steps, wall %.0f s, Mkept %.3e, m range %.2e-%.2e'
          % (out, nstep, time.time() - t0w, Mk[-1], m.min(), m.max()))


if __name__ == '__main__':
    main()
