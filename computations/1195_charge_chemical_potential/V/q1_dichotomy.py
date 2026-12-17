"""Q1: (a) numerical illustration of the dichotomy in the radial reduction;
(b) g_bar - g_mob and Delta mu_c for a Milky-Way-like galaxy (and a dwarf), D = 1,2,3."""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from common import *

out = []
P = lambda *a: (print(*a), out.append(' '.join(str(x) for x in a)))

# ---- (a) C^1 but not C^2 : jump of d2eps/dh2 across h = p ----
b = 0.3; p = pstar(b)[0]
e = 1e-5
for hh in [p - 1e-3, p + 1e-3]:
    d2 = (eps(b, hh + e) - 2 * eps(b, hh) + eps(b, hh - e)) / e**2
    P('(a) b=0.3, h=%.4f  d2eps/dh2=%.6f' % (hh, float(np.ravel(d2)[0])))
vpp = (vp(np.array([p + 1e-7])) - vp(np.array([p - 1e-7]))) / 2e-7
P('(a) predicted jump v\'\'(p) = %.6f' % vpp[0])
# continuity of g_mob, g_bar across h=p
for s in [-1e-9, 1e-9]:
    P('(a) across h=p: g_bar=%.9f g_mob=%.9f' % (g_bar(b, p + s)[0], g_mob(b, p + s)[0]))
# free fall test: d eps/db - d eps/dh = g_mob - g_bar
P('(a) in polarized branch g_mob does not depend on b: g_mob(0.1,0.05), g_mob(1,0.05) =',
  g_mob(0.1, 0.05)[0] if np.ndim(g_mob(0.1,0.05)) else g_mob(0.1, 0.05), g_mob(1.0, 0.05))
P('(a) in polarized branch g_bar does not depend on h: g_bar(0.3,0.01), g_bar(0.3,0.2) =',
  g_bar(0.3, 0.01), g_bar(0.3, 0.2))


# ---- (b) galaxies ----
def galaxy(Mb, Rd, Ms, D, label, rw_list=(None,)):
    m200 = m200_from_mstar(Ms)
    halo = NFW(m200, D)
    r = np.logspace(-2, 4.5, 40000)   # kpc, up to ~30 Mpc
    bb = G * mass_expdisk_sph(r, Mb, Rd) / r**2 / A0
    hh = G * halo.mass(r) / r**2 / A0
    pp = pstar(bb)
    gb = g_bar(bb, hh); gm = g_mob(bb, hh)
    integ = (bb - np.minimum(vp(hh), bb))          # (g_np - g_mob)/a0 = (b - v'(h))_+
    # Delta mu(r) = a0 * int_r^Rw integ dr'
    cum = cumulative_trapezoid(integ, r, initial=0.0)
    res = {}
    P('\n== %s  Mb=%.2e Rd=%.2f M*=%.2e  M200(capped)=%.3e c=%.2f r200=%.1f rs=%.1f D=%g' %
      (label, Mb, Rd, Ms, m200, halo.c, halo.r200, halo.rs, D))
    pol = hh < pp
    # polarized intervals
    edges = np.flatnonzero(np.diff(pol.astype(int)))
    P('   polarized (h<p) at r->0:', pol[0], '; switches at r =', ', '.join('%.2f' % r[i] for i in edges), 'kpc')
    for Rw in rw_list:
        if Rw is None:
            dmu = A0 * (cum[-1] - cum)
            # tail beyond 30 Mpc: b ~ GMb/(a0 r^2) -> int = G Mb/(a0 r)
            dmu += G * Mb / r[-1]
            tag = 'inf'
        else:
            k = np.searchsorted(r, Rw)
            dmu = np.where(r < Rw, A0 * (cum[k] - cum), 0.0)
            tag = '%g' % Rw
        res[tag] = dmu
    # Newtonian potential depth of baryons -Phi_b(r) = G Mb(<r)/r + G int_r^inf 4 pi r rho
    phib = G * mass_expdisk_sph(r, Mb, Rd) / r + G * (cumulative_trapezoid(
        mass_expdisk_sph(r, Mb, Rd) / r**2, r, initial=0)[-1] - cumulative_trapezoid(mass_expdisk_sph(r, Mb, Rd) / r**2, r, initial=0)) - G*mass_expdisk_sph(r,Mb,Rd)/r
    # simpler: -Phi_b(r) = int_r^inf G M(<r')/r'^2 dr'
    I = cumulative_trapezoid(G * mass_expdisk_sph(r, Mb, Rd) / r**2, r, initial=0)
    phib = (I[-1] - I) + G * Mb / r[-1]
    P('   r[kpc]   b      h      p     h<p  (gbar-gmob)/a0  (gN-gmob)/a0  Dmu_c(inf)[km2/s2]  Dmu_c(Rw=r200)  -Phi_b,N  Dmu/(-Phi_b)')
    for rr in [0.5, 2, 5, 8, 15, 30, 60, 100, 200, 500]:
        i = np.searchsorted(r, rr)
        k200 = np.searchsorted(r, halo.r200)
        d200 = A0 * (cum[k200] - cum[i]) if rr < halo.r200 else 0.0
        P('   %6.1f  %.4f %.4f %.4f  %d   %.4f        %.4f       %9.0f        %9.0f   %9.0f  %.3f' % (
            rr, bb[i], hh[i], pp[i], pol[i], gb[i] - gm[i], integ[i], res['inf'][i], d200, phib[i],
            res['inf'][i] / phib[i]))
    return r, bb, hh, pp, res


for D in [1, 2, 3]:
    galaxy(6e10, 3.0, 6e10, D, 'Milky Way-like')
for D in [1, 2, 3]:
    galaxy(1e9, 1.2, 1e9, D, 'Dwarf M*=1e9 (Mb=M*, Rd=1.2 [P])')

open('q1_out.txt', 'w').write('\n'.join(out) + '\n')
