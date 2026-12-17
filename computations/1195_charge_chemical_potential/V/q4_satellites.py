"""Q4: order-of-magnitude check for MW satellites [P values quoted from memory, not re-verified].
At the satellite's half-light radius r12: own charge field h_sat = 3 sigma^2/(a0 r12) (Wolf et al. 2010-type
mass estimator, charge-dominated), baryon field of host + satellite, host charge field (MW model of q1, D=1,2).
Scalar (aligned) sums, i.e. the radial reduction applied naively; the 3D phase rule is ambiguous (Q2)."""
import numpy as np
from common import *

Mb, Rd, Ms = 6e10, 3.0, 6e10
halo = {D: NFW(m200_from_mstar(Ms), D) for D in (1, 2)}
sats = {  # name: (galactocentric distance kpc, M* Msun, r12 kpc (3D half-light), sigma km/s)  [P, memory]
    'Draco':   (76.0, 3e5, 0.27, 9.1),
    'Fornax':  (147.0, 2e7, 0.94, 11.7),
    'Sculptor': (86.0, 2e6, 0.37, 9.2),
    'Sgr core': (18.0, 2e7, 1.5, 11.4),
    'Crater II': (117.0, 3e5, 1.4, 2.7),
}
L = []
for D in (1, 2):
    for name, (dist, mst, r12, sig) in sats.items():
        bh = G * mass_expdisk_sph(dist, Mb, Rd) / dist**2 / A0
        hh = G * halo[D].mass(dist) / dist**2 / A0
        bs = G * 0.5 * mst / r12**2 / A0
        hs = 3 * sig**2 / r12 / A0
        p_host = pstar(bh)[0]; p_tot = pstar(bh + bs)[0]
        host_pol = hh < p_host
        sat_closed_at_r12 = (hs + hh) >= p_tot
        # differential acceleration stars vs charge if the satellite material were in the polarized branch
        da = (bh + p_host) - (hh + vp(np.array([hh]))[0])
        gint = sig**2 / r12 / A0
        L.append('D=%d %-9s d=%5.0f  host: b=%.4f h=%.4f p=%.4f host polarized=%s | sat: h_sat(r12)=%.3f b_sat=%.4f -> closed at r12: %s | if polarized: |g_bar-g_mob|_host=%.3f a0 vs sigma^2/r12=%.3f a0 (ratio %.1f)' % (
            D, name, dist, bh, hh, p_host, host_pol, hs, bs, sat_closed_at_r12, abs(da), gint, abs(da) / gint))
print('\n'.join(L)); open('q4_out.txt', 'w').write('\n'.join(L) + '\n')
