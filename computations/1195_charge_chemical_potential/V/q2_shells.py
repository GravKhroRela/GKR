"""Q2 (spherical): energy conservation of shell dynamics derived from the reduction.
G = a0 = 1. E_pot = int_0^Rmax r^2 eps(Mb(<r)/r^2, Mc(<r)/r^2) dr (+ constant tail beyond Rmax).
Force on shell k (mass m_k): F_k = -dE/dr_k = r_k^2 [eps(incl k) - eps(excl k)]  (exact, finite m_k).
Equation: m r'' = F + m j^2/r^3. Leapfrog KDK. Branches (h<p, h>=p), max/min kinks and shell crossings included."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from common import eps, g_bar, g_mob, pstar

XG, WG = leggauss(24)
RMAX = 400.0

def masses_at(r_eval, r, m, kind):
    """enclosed (strictly inside) baryon / charge mass at radii r_eval."""
    out_b = np.zeros_like(r_eval); out_c = np.zeros_like(r_eval)
    for sel, out in ((kind == 0, out_b), (kind == 1, out_c)):
        rs = r[sel]; ms = m[sel]
        o = np.argsort(rs); cs = np.concatenate([[0], np.cumsum(ms[o])])
        out[:] = cs[np.searchsorted(rs[o], r_eval, side='left')]
    return out_b, out_c

def forces(r, m, kind):
    Mb, Mc = masses_at(r, r, m, kind)          # excluding self (and shells at larger r)
    Mb_in = Mb + np.where(kind == 0, m, 0.0); Mc_in = Mc + np.where(kind == 1, m, 0.0)
    e_ex = eps(Mb / r**2, Mc / r**2); e_in = eps(Mb_in / r**2, Mc_in / r**2)
    return r**2 * (e_in - e_ex)

def epot(r, m, kind):
    edges = np.concatenate([[0.0], np.sort(r), [RMAX]])
    tot = 0.0
    for a, bnd in zip(edges[:-1], edges[1:]):
        if bnd <= a:
            continue
        x = 0.5 * (bnd - a) * XG + 0.5 * (bnd + a); w = 0.5 * (bnd - a) * WG
        mid = 0.5 * (a + bnd)
        Mb = m[(kind == 0) & (r < mid)].sum(); Mc = m[(kind == 1) & (r < mid)].sum()
        # refine: split each interval in 8 sub-intervals for accuracy
        sub = np.linspace(a, bnd, 9)
        for s0, s1 in zip(sub[:-1], sub[1:]):
            xx = 0.5 * (s1 - s0) * XG + 0.5 * (s1 + s0); ww = 0.5 * (s1 - s0) * WG
            tot += (ww * xx**2 * eps(Mb / xx**2, Mc / xx**2)).sum()
    return tot

def setup(seed=0, Mc_tot=4.0, rsc=3.0):
    rng = np.random.default_rng(seed)
    nb, nc = 20, 40
    Mb_tot = 1.0
    # baryons: Hernquist a=0.5 ; charge: NFW-like rs=3 truncated at 30
    ub = (np.arange(nb) + 0.5) / nb
    rb = 0.5 * np.sqrt(ub) / (1 - np.sqrt(ub))
    rr = np.logspace(-2, np.log10(30), 4000); mm = np.log(1 + rr / rsc) - (rr / rsc) / (1 + rr / rsc); mm /= mm[-1]
    uc = (np.arange(nc) + 0.5) / nc
    rc = np.interp(uc, mm, rr)
    r = np.concatenate([rb, rc]); kind = np.concatenate([np.zeros(nb, int), np.ones(nc, int)])
    m = np.concatenate([np.full(nb, Mb_tot / nb), np.full(nc, Mc_tot / nc)])
    F = forces(r, m, kind)
    gcirc = -F / m
    j = np.sqrt(np.maximum(gcirc, 0) * r**3) * rng.uniform(0.85, 1.1, r.size)   # sub-circular -> radial motion
    vr = rng.normal(0, 0.05, r.size)
    return r, vr, j, m, kind

def run(dt, T, r, vr, j, m, kind):
    r = r.copy(); vr = vr.copy()
    acc = lambda r: forces(r, m, kind) / m + j**2 / r**3
    E0 = 0.5 * (m * (vr**2 + j**2 / r**2)).sum() + epot(r, m, kind)
    a = acc(r); nstep = int(round(T / dt)); Es = []
    for i in range(nstep):
        vr += 0.5 * dt * a; r += dt * vr; a = acc(r); vr += 0.5 * dt * a
        if (i + 1) % max(1, nstep // 20) == 0:
            run.rmin = min(getattr(run, 'rmin', 1e9), r.min())
            Es.append(0.5 * (m * (vr**2 + j**2 / r**2)).sum() + epot(r, m, kind))
    Es = np.array(Es)
    return E0, Es, r

if __name__ == '__main__':
    L = []
    def P(s): print(s); L.append(s)
    for Mc_tot, rsc in [(4.0, 3.0), (10.0, 0.7)]:
        r, vr, j, m, kind = setup(0, Mc_tot, rsc)
        Mb_, Mc_ = masses_at(r, r, m, kind); b = Mb_ / r**2; h = Mc_ / r**2
        P('== charge Mc=%g rs=%g ; initial shells in polarized branch (h<p): %d / %d' % (Mc_tot, rsc, (h < pstar(b)).sum(), r.size))
        dr = 1e-6
        for k in [5, 30]:
            rp = r.copy(); rp[k] += dr; rm = r.copy(); rm[k] -= dr
            P('   force check shell %d: F=% .8e  -dE/dr=% .8e' % (k, forces(r, m, kind)[k], -(epot(rp, m, kind) - epot(rm, m, kind)) / (2 * dr)))
        T = 30.0
        for dt in [0.008, 0.004, 0.002, 0.001]:
            E0, Es, rf = run(dt, T, r, vr, j, m, kind)
            bf, hf = masses_at(rf, rf, m, kind); bf /= rf**2; hf /= rf**2
            P('   dt=%.5f  E0=% .8f  max|E-E0|/|E0| = %.2e   final = %.2e  (polarized shells at end: %d/%d)' % (
                dt, E0, np.max(np.abs(Es - E0)) / abs(E0), abs(Es[-1] - E0) / abs(E0), (hf < pstar(bf)).sum(), r.size))
    open('q2_shells_out.txt', 'w').write('\n'.join(L) + '\n')
