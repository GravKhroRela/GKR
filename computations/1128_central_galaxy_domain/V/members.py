"""Dossier 1128, verifier V: what R2 ("all charge inside a domain belongs to it, contact at lambda=1")
would do to a polarised cluster member (1124 Q3, 1126 UDGs of Coma).

Coma reference of 1126: M200 = 1.3e15, c = 4, z = 0.023.  UDG baryons: Hernquist, R_e = 2.5 kpc.
Order-of-magnitude: the member's charge is the law phantom around its baryons (isolated law),
the cluster charge streams through at v_rel; with contact at lambda=1 (R2) every quantum that
enters is thermalised in the member frame if tau >> 1, so the member's charge absorbs the
momentum flux rho_cl v^2 per unit area: a_drag = rho_cl v^2 pi r^2 / M_ch(<r).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from model import NFW, Hernquist, G, A0, FB
from law import q_of_g, phantom_density

MSUN_KPC3 = 1.989e33 / (3.0857e21) ** 3
KPC = 3.0857e21
GYR_KPC = 3.156e16 / 3.0857e16   # 1 km/s * 1 Gyr in kpc

out = []
P = lambda s='': (print(s), out.append(s))

halo = NFW(1.3e15, c=4.0, z=0.023)
P('# Members under R2 (order of magnitude)')
P('Coma: r200 = %.0f kpc, rs = %.0f kpc' % (halo.r200, halo.rs))
r = np.logspace(-2, 2.5, 3000)
P('| d/R200 | rho_cl [Msun/kpc^3] | M_b | r [kpc] | M_ch(<r) | g_int(r)/a0 | v_rel | a_drag/g_int | swept mass per Gyr / M_ch | tau (m=6e-3 eV) |')
P('|---|---|---|---|---|---|---|---|---|---|')
for dR in (0.3, 0.5, 1.0):
    rho_cl = (1 - FB) * halo.rho(dR * halo.r200)
    for Mb in (1e8, 1e9):
        b = Hernquist(Mb, 2.5)
        gb = G * b.M(r) / r ** 2
        q = q_of_g(gb)
        rho = phantom_density(r, q)
        for rr in (2.5, 7.5, 15.0):
            qq = np.interp(rr, r, q)
            Mch = rr ** 2 * qq / G
            gint = np.interp(rr, r, gb) + qq
            col = Mch / (np.pi * rr ** 2) * MSUN_KPC3 * KPC   # mean column, g/cm^2 (order of magnitude)
            tau = col * 1.48e15 * (6e-3) ** 5
            for v in (1000.0,):
                a = rho_cl * v ** 2 * np.pi * rr ** 2 / Mch
                sw = rho_cl * v * GYR_KPC * np.pi * rr ** 2 / Mch
                P('| %.1f | %.2e | %.0e | %.1f | %.2e | %.3f | %.0f | %.1f | %.1f | %.1e |' % (
                    dR, rho_cl, Mb, rr, Mch, gint / A0, v, a / gint, sw, tau))
P()
P('m threshold for tau = 1 across r = 7.5 kpc of a 1e8 Msun UDG: m ~ (1/(col*1.48e15))^(1/5) eV')
b = Hernquist(1e8, 2.5)
q = q_of_g(G * b.M(r) / r ** 2)
qq = np.interp(7.5, r, q)
col = (7.5 ** 2 * qq / G) / (np.pi * 7.5 ** 2) * MSUN_KPC3 * KPC
P('  col = %.2e g/cm^2 -> m(tau=1) = %.2e eV' % (col, (1 / (col * 1.48e15)) ** 0.2))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_members.txt'), 'w') as fh:
    fh.write('\n'.join(out) + '\n')
