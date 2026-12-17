"""Q3 complement: S1 for the Milky-Way-like case allowing shell crossing.
Shells k (mass dm_k) solve r^3 g_f(r) = I_k with g_f from the current positions of all other shells
(fixed point, damped). Same diagnostics as q3_adiabatic.py."""
import numpy as np
from scipy.optimize import brentq
from common import *

def run(Mb, Rd, Ms, rng_obs, label, out, damp=0.3):
    m200 = m200_from_mstar(Ms); halo = NFW(m200)
    edges = np.concatenate([[0.0], np.logspace(np.log10(0.01 * halo.rs), np.log10(halo.r200), 600)])
    dm = np.diff(halo.mass(edges)); r_i = np.sqrt(np.maximum(edges[:-1], 1e-3 * halo.rs) * edges[1:])
    r_i[0] = 0.5 * edges[1]
    m_enc_i = halo.mass(r_i)                    # charge inside initial radius (approx incl. half)
    I = G * r_i * (mass_expdisk_sph(r_i, Mb, Rd) + m_enc_i)
    r_f = r_i.copy()
    for it in range(400):
        o = np.argsort(r_f); cs = np.cumsum(dm[o]) - 0.5 * dm[o]; rs_sorted = r_f[o]
        def Mc(r):
            return np.interp(r, rs_sorted, cs, left=0.0, right=cs[-1] + 0.5 * dm[o][-1])
        new = np.empty_like(r_f)
        for k in range(r_f.size):
            def f(lr):
                r = 10**lr; m = Mc(r); h = G * m / r**2 / A0
                b = G * mass_expdisk_sph(r, Mb, Rd) / r**2 / A0
                return G * m * r + A0 * r**3 * min(vp(np.array([h]))[0], b) - I[k]
            lo, hi = np.log10(r_i[k]) - 3, np.log10(r_i[k]) + 3
            try:
                new[k] = 10 ** brentq(f, lo, hi, xtol=1e-10)
            except ValueError:
                new[k] = r_f[k]
        delta = np.max(np.abs(new / r_f - 1))
        r_f = (1 - damp) * r_f + damp * new
        if delta < 1e-7: break
    o = np.argsort(r_f); cs = np.cumsum(dm[o])
    rr = np.logspace(np.log10(rng_obs[0]), np.log10(rng_obs[1]), 300)
    b = G * mass_expdisk_sph(rr, Mb, Rd) / rr**2 / A0; p = pstar(b); thr = 1.1025 * (b + p) - b
    h0 = G * halo.mass(rr) / rr**2 / A0
    hf = G * np.interp(rr, r_f[o], cs, left=0.0) / rr**2 / A0
    D0 = np.max(h0 / thr); Dn = np.max(hf / thr)
    ncross = np.sum(np.diff(r_f) < 0)
    out.append('== %s S1 with crossing allowed: iterations=%d last delta=%.1e, inverted neighbour pairs=%d' % (label, it + 1, delta, ncross))
    out.append('   Dneed(NFW)=%.3f Dneed(final)=%.3f D_eff=%.2f ; max h_f/p in range=%.3f ; law exact everywhere: %s' % (
        D0, Dn, D0 / Dn, np.max(hf / p), np.all(hf <= p)))
    for R in [1, 3, 5, 10, 15, 20, 30, 50]:
        if R < rng_obs[0] or R > rng_obs[1]: continue
        k = min(np.searchsorted(rr, R), rr.size - 1)
        out.append('   r=%5.1f  h_NFW=%.3f h_f=%.3f p=%.3f  h_NFW/h_f=%.2f  closed(h_f>=p)=%s' % (rr[k], h0[k], hf[k], p[k], h0[k] / hf[k], hf[k] >= p[k]))

out = []
run(6e10, 3.0, 6e10, (1.0, 50.0), 'Milky Way-like', out)
run(6e10, 3.0, 6e10, (1.0, 30.0), 'Milky Way-like (range 1-30 kpc)', out)
print('\n'.join(out)); open('q3_crossing_out.txt', 'w').write('\n'.join(out) + '\n')
