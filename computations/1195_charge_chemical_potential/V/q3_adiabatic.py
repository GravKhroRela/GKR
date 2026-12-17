"""Q3: adiabatic response of an inherited NFW charge to the opening of a polarized domain.
Circular-orbit invariant r * M_eff(r) = r^3 g(r)/G, shells labelled by enclosed charge mass m (no crossing,
checked a posteriori). Baryons held fixed (spherical exponential disk) [P].
 S1 (protocol): NFW in equilibrium with b+h (closed phase), then opening: g_f = a0[h_f + min(v'(h_f), b)].
 S3 (consistent with DM-only NFW): NFW in equilibrium with its own field h only before baryons condense;
     path independence of the invariant => end state depends only on initial and final fields.
 S1-Gnedin: invariant r * M(rbar), rbar = 0.85 r200 (r/r200)^0.8 (Gnedin et al. 2004), fixed-point iteration.
Dilution diagnostics: ratio h_NFW/h_f at fixed radius, and D_eff = Dneed(NFW)/Dneed(final) with
Dneed = max_r h / thr, thr = 1.1025 (b + p) - b (5 % in velocity, as in V_1193)."""
import numpy as np
from scipy.optimize import brentq
from common import *

def gf_r3(r, m, Mb, Rd):
    """r^3 g_f(r) for a shell enclosing charge m at r (units kpc, (km/s)^2)."""
    h = G * m / r**2 / A0
    b = G * mass_expdisk_sph(r, Mb, Rd) / r**2 / A0
    return G * m * r + A0 * r**3 * np.minimum(vp(np.atleast_1d(h))[0], b)

def solve(Mb, Rd, Ms, label, rng_obs, out):
    m200 = m200_from_mstar(Ms); halo = NFW(m200)
    r_i = np.logspace(np.log10(0.02 * halo.rs), np.log10(halo.r200), 400)
    m = halo.mass(r_i)
    res = {}
    for scen in ['S1', 'S3']:
        if scen == 'S1':
            I = G * r_i * (mass_expdisk_sph(r_i, Mb, Rd) + m)
        else:
            I = G * r_i * m
        r_f = np.empty_like(r_i)
        for k in range(r_i.size):
            f = lambda lr: gf_r3(10**lr, m[k], Mb, Rd) - I[k]
            r_f[k] = 10 ** brentq(f, np.log10(r_i[k]) - 3, np.log10(r_i[k]) + 3, xtol=1e-12)
        res[scen] = r_f
    # Gnedin variant for S1 (fixed point)
    def rbar(r): return 0.85 * halo.r200 * (r / halo.r200) ** 0.8
    I = r_i * (mass_expdisk_sph(rbar(r_i), Mb, Rd) + halo.mass(rbar(r_i)))     # G dropped
    r_f = res['S1'].copy()
    for it in range(300):
        o = np.argsort(r_f)
        Mc_of = lambda r: np.interp(r, r_f[o], m[o], left=0.0)  # inner tail below 0.02 rs ignored
        rb = rbar(r_f)
        hb = G * Mc_of(rb) / rb**2 / A0; bb = G * mass_expdisk_sph(rb, Mb, Rd) / rb**2 / A0
        Meff = rb**2 * A0 * (hb + np.minimum(vp(hb), bb)) / G
        new = I / Meff
        if np.max(np.abs(new / r_f - 1)) < 1e-10: break
        r_f = 0.5 * r_f + 0.5 * new
    res['S1G'] = r_f
    # diagnostics
    rr = np.logspace(np.log10(rng_obs[0]), np.log10(rng_obs[1]), 300)
    b = G * mass_expdisk_sph(rr, Mb, Rd) / rr**2 / A0; p = pstar(b)
    thr = 1.1025 * (b + p) - b
    h0 = G * halo.mass(rr) / rr**2 / A0
    D0 = np.max(h0 / thr)
    out.append('\n== %s : Mb=%.1e Rd=%.1f M200=%.3e c=%.2f rs=%.1f ; observed range %s kpc ; Dneed(NFW) = %.3f ; max h/p (NFW) = %.3f' % (
        label, Mb, Rd, m200, halo.c, halo.rs, rng_obs, D0, np.max(h0 / p)))
    for scen in ['S1', 'S1G', 'S3']:
        r_f = res[scen]
        mono = np.all(np.diff(r_f) > 0)
        hf = G * np.interp(rr, r_f, m, left=0.0) / rr**2 / A0
        # inner part below first shell: assume constant density core extrapolation -> use m(r_f[0]) (r/r_f0)^3
        inner = rr < r_f[0]
        hf[inner] = G * m[0] * (rr[inner] / r_f[0])**3 / rr[inner]**2 / A0
        Dn = np.max(hf / thr)
        line = '  %-4s no-crossing=%s  Dneed(final)=%.3f  D_eff=Dneed(NFW)/Dneed(final)=%.2f  max h_f/p=%.3f  law exact (h_f<=p) everywhere in range: %s' % (
            scen, mono, Dn, D0 / Dn, np.max(hf / p), np.all(hf <= p))
        out.append(line)
        for R in [rng_obs[0], 2 * rng_obs[0], 0.1 * rng_obs[1], 0.3 * rng_obs[1], rng_obs[1]]:
            k = np.searchsorted(rr, R)
            k = min(k, rr.size - 1)
            out.append('       r=%6.2f kpc  h_NFW/h_f = %.2f   h_f/p = %.3f' % (rr[k], h0[k] / hf[k], hf[k] / p[k]))
        # expansion factor of shells at a few initial radii
        for R in [1.0, 5.0, 20.0]:
            if R < r_i[0] or R > r_i[-1]: continue
            k = np.searchsorted(r_i, R)
            out.append('       shell initially at %5.1f kpc -> %6.2f kpc (x%.2f)' % (r_i[k], r_f[k], r_f[k] / r_i[k]))
    return res

out = []
solve(6e10, 3.0, 6e10, 'Milky Way-like', (1.0, 50.0), out)
solve(1e9, 1.2, 1e9, 'Dwarf M*=1e9, Mb=1e9, Rd=1.2 [P]', (0.3, 10.0), out)
solve(3e9, 1.2, 1e9, 'Dwarf M*=1e9, Mb=3e9 (gas-rich) [P]', (0.3, 10.0), out)
solve(1e9, 0.8, 1e9, 'Dwarf M*=1e9, Mb=1e9, Rd=0.8 [P]', (0.3, 10.0), out)
print('\n'.join(out))
open('q3_out.txt', 'w').write('\n'.join(out) + '\n')
