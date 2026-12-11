"""Dossier 1129, verifier V: analytic budget.
(1) energy to turn the charge cusp into a core r_c = 10-20 kpc,
(2) AGN mechanical energy, (3) per-cycle energy gain of the charge for
impulsive gas removal + impulsive (PG12) or adiabatic re-accretion, from
orbit averages in the frozen potentials, (4) cycles needed.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from m1129 import (sample_kept, G, Halo, Hern, bcg, Model, turning_points, orbit_avg, MSUN_G,
                   KMS2_CGS, TU_GYR)

ERG = MSUN_G * KMS2_CGS          # Msun (km/s)^2 in erg
out = []
def P(s=''):
    print(s); out.append(s)


def charge_energy(halo, Mc_fn, ext, Rmax):
    """E = K + W_self + W_ext for a charge with enclosed mass Mc_fn, isotropic
    Jeans equilibrium in charge + external (list of Hern) potential."""
    r = np.logspace(-4, np.log10(Rmax), 20000)
    Mc = Mc_fn(r)
    rho = np.gradient(Mc, r) / (4 * np.pi * r ** 2)
    Mt = Mc + sum(e.M(r) for e in ext)
    g = G * Mt / r ** 2
    # rho sigma^2 (r) = int_r^Rmax rho g dr  (+ outer NFW tail, identical in both)
    integ = rho * g
    cum = np.concatenate([[0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(r))])
    P_r = cum[-1] - cum
    K = 1.5 * np.trapezoid(P_r * 4 * np.pi * r ** 2, r)
    Wself = -np.trapezoid(G * Mc * rho * 4 * np.pi * r, r)
    Wext = np.trapezoid(rho * sum(e.phi(r) for e in ext) * 4 * np.pi * r ** 2, r)
    # boundary pressure term P(Rmax)=0 in both; differences converge since profiles coincide outside
    return K + Wself + Wext, K, Wself, Wext


def main():
    P('# V1129 analytic budget')
    P('Units: kpc, Msun, km/s; 1 Msun (km/s)^2 = %.3e erg; 1 Gyr = 3.156e16 s' % ERG)
    P()
    for M200 in [1e15, 4e14]:
        h = Halo(M200)
        b = bcg()
        P('## M200 = %.1e : c200 = %.3f, r200 = %.0f kpc, rs = %.0f kpc, 0.003-0.03 r200 = %.1f-%.1f kpc'
          % (M200, h.c, h.r200, h.rs, 0.003 * h.r200, 0.03 * h.r200))
        for r in [3, 5, 10, 14, 20, 30, 50]:
            P('   r=%3d kpc: M_charge=%.3e  M_BCG=%.3e  M_gas(1e11,a=5)=%.3e  ratio gas/(charge+BCG)=%.3f'
              % (r, h.M(r), b.M(r), Hern(1e11, 5).M(r), Hern(1e11, 5).M(r) / (h.M(r) + b.M(r))))
        Rmax = 10 * h.r200
        E0 = charge_energy(h, h.M, [b], Rmax)
        P('### Energy needed (cored charge, Read+16 form M_core = M_NFW tanh(r/r_c), same mass outside; BCG static)')
        P('| r_c [kpc] | dE [Msun (km/s)^2] | dE [erg] | dK | dW_self | dW_BCG | M_charge(<r_c) cusp |')
        P('|---|---|---|---|---|---|---|')
        need = {}
        for rc in [10.0, 14.0, 20.0]:
            Mf = lambda r, rc=rc: h.M(r) * np.tanh(r / rc)
            E1 = charge_energy(h, Mf, [b], Rmax)
            d = [E1[i] - E0[i] for i in range(4)]
            need[rc] = d[0] * ERG
            P('| %g | %.3e | %.3e | %.2e | %.2e | %.2e | %.2e |' % (rc, d[0], d[0] * ERG, d[1], d[2], d[3], h.M(rc)))
        # same without BCG (pure charge) for reference
        E0n = charge_energy(h, h.M, [], Rmax)
        E1n = charge_energy(h, lambda r: h.M(r) * np.tanh(r / 14.0), [], Rmax)
        P('   (no BCG, r_c = 14: dE = %.3e erg)' % ((E1n[0] - E0n[0]) * ERG))
        P()
        P('### AGN mechanical energy (cavity power x duration) and C1 ratio for r_c = 14 (20) kpc')
        P('| P_cav [erg/s] | t [Gyr] | E_AGN [erg] | E_AGN/dE(14) | E_AGN/dE(20) |')
        P('|---|---|---|---|---|')
        for Pc in [1e44, 1e45, 1e46]:
            for t in [1, 3, 6]:
                Ea = Pc * t * 3.156e16
                P('| %.0e | %d | %.2e | %.1e | %.1e |' % (Pc, t, Ea, Ea / need[14.0], Ea / need[20.0]))
        P()

        # --- per-cycle gain from orbit averages (charge potential frozen)
        P('### Per-cycle energy gain of the charge (orbit-averaged, frozen charge potential, Hernquist gas a_g = 5 kpc)')
        P('Impulsive removal: E -> E + dPhi(r).  (a) impulsive return after phase mixing (Pontzen & Governato 2012 two-step'
          ' argument, from memory): E -> E + dPhi(r) - <dPhi>_orbit2 ; (b) adiabatic return: J_r(orbit2 in Phi2) conserved'
          ' while Phi2 -> Phi1.')
        P('| M_g | dE_cycle (a) [erg] | dE_cycle (b) [erg] | (b) gain/<dPhi> (apo<20 kpc) | N_cyc (a) r_c=14 | N_cyc (b) r_c=14 | N_cyc (b) r_c=10 |')
        P('|---|---|---|---|---|---|---|')
        rng = np.random.default_rng(1129)
        gains = {}
        for Mg in [1e10, 5e10, 1e11]:
            m1 = Model(M200, Mg=Mg)
            phi1 = m1.phi
            gas = Hern(Mg, 5.0)
            phi2 = lambda r: phi1(r) - gas.phi(r)           # gas removed
            dphi = lambda r: -gas.phi(r)                     # Phi2 - Phi1 > 0
            # sample charge particles with r < 200 kpc from the DF (positions ~ rho r^2, speeds from f)
            N = 5000
            r0, vr0, vt0, mpart, ecut, (rgk, Mk) = sample_kept(m1, 500.0, N, rng)
            v = np.hypot(vr0, vt0)
            L = r0 * vt0
            E = 0.5 * v ** 2 + phi1(r0)
            mp = mpart[0]
            # orbit-1 phases: K time-weighted nodes per orbit (removes first-order phase noise)
            K = 24
            rp1, ra1 = turning_points(phi1, E, L, r0)
            th = (np.arange(K) + 0.5) / K * np.pi
            cc = 0.5 * (ra1 + rp1)[:, None]; dd = 0.5 * (ra1 - rp1)[:, None]
            rk = cc - dd * np.cos(th)[None, :]
            vr2 = 2 * (E[:, None] - phi1(rk)) - (L[:, None] / rk) ** 2
            wt = dd * np.sin(th)[None, :] / np.sqrt(np.clip(vr2, 1e-30, None))
            wt /= wt.sum(1, keepdims=True)
            Ef = np.repeat(E, K); Lf = np.repeat(L, K); rf = rk.ravel(); wf = wt.ravel()
            E2 = Ef + dphi(rf)
            rp, ra = turning_points(phi2, E2, Lf, rf)
            Jr2, _, avg2 = orbit_avg(phi2, E2, Lf, rp, ra, dphi)
            Ea = E2 - avg2                                   # (a) impulsive return after phase mixing
            lo = Ef - 0.3 * np.abs(Ef); hi = E2.copy()
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                r_in = rguess(phi1, mid, Lf, rf)
                ok = r_in > 0
                rpa, raa = turning_points(phi1, mid, Lf, np.where(ok, r_in, 1.0))
                J1, _, _ = orbit_avg(phi1, mid, Lf, rpa, raa)
                J1 = np.where(ok, J1, 0.0)
                big = J1 > Jr2
                hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
            Eb = 0.5 * (lo + hi)
            dEa = ((Ea - Ef) * wf).reshape(N, K).sum(1)
            dEb = ((Eb - Ef) * wf).reshape(N, K).sum(1)
            # sanity: first-order check, <dPhi(r)>_orbit1 vs E2-E phase mean
            gap1 = (dphi(rf) * wf).reshape(N, K).sum(1)
            rcirc = rguess(phi1, E + 1e9, L, r0)             # guiding radius of L (for binning)
            in10 = ra1 < 20
            P('| %.0e | %.2e | %.2e | %.4f | %.0f | %.0f | %.0f |' % (
                Mg, mp * dEa.sum() * ERG, mp * dEb.sum() * ERG, (dEb[in10] / gap1[in10]).mean(),
                need[14.0] / (mp * dEa.sum() * ERG), need[14.0] / (mp * dEb.sum() * ERG),
                need[10.0] / (mp * dEb.sum() * ERG)))
            gains[Mg] = (ra1, dEb, gap1, E)
            # radial profile of mean gain
        P('(column 4: mean over orbits with apocentre < 20 kpc of gain/<dPhi>_orbit, i.e. fraction of the potential jump kept)')
        for Mg in [1e10, 1e11]:
            ra1, dEb, gap1, E = gains[Mg]
            s = '   M_g=%.0e, (b) mean gain / |E| by apocentre: ' % Mg
            for a_, b_ in [(0, 5), (5, 10), (10, 20), (20, 50), (50, 150)]:
                sel = (ra1 >= a_) & (ra1 < b_)
                s += '[%g-%g kpc, n=%d]: %.2e  ' % (a_, b_, sel.sum(), np.mean(dEb[sel] / np.abs(E[sel])))
            P(s)
        # energy to remove gas: unbinding from centre vs lifting to 100 kpc
        P()
        P('### Energy to move the central gas (per expulsion)')
        m1 = Model(M200, Mg=1e11)
        for Mg in [1e10, 5e10, 1e11]:
            gas = Hern(Mg, 5.0)
            # mean potential of the gas, lifted to 100 kpc and to infinity
            r = np.logspace(-3, 3, 4000)
            dm = np.gradient(gas.M(r), r)
            phim = np.trapezoid(dm * m1.phi(r), r) / Mg
            Elift = Mg * (m1.phi(100.0) - phim) * ERG
            Eunb = -Mg * phim * ERG
            v_imp = 95.0 / 1e-3 / TU_GYR   # 95 kpc in 1 Myr -> km/s
            P('   M_g=%.0e: lift to 100 kpc %.2e erg, unbind %.2e erg; per 30 cycles lift %.2e erg; mean speed for 1 Myr removal over ~95 kpc = %.0f km/s'
              % (Mg, Elift, Eunb, 30 * Elift, v_imp))
        P()
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_analytic.txt'), 'w').write('\n'.join(out) + '\n')


def rguess(phi, E, L, r0):
    """Radius inside the orbit (E,L): the circular radius of L (where p is maximal);
    returns -1 if the orbit does not exist (p<0 there)."""
    # circular radius: L^2 = r^3 dphi/dr; bisection in log r
    lo = np.full_like(E, np.log(1e-7)); hi = np.full_like(E, np.log(1e5))
    for _ in range(60):
        m = 0.5 * (lo + hi); r = np.exp(m)
        dr = 1e-4 * r
        gr = (phi(r + dr) - phi(r - dr)) / (2 * dr)
        f = r ** 3 * gr - L ** 2
        hi = np.where(f > 0, m, hi); lo = np.where(f > 0, lo, m)
    rc = np.exp(0.5 * (lo + hi))
    p = 2 * (E - phi(rc)) - (L / rc) ** 2
    return np.where(p > 0, rc, -1.0)


if __name__ == '__main__':
    main()
