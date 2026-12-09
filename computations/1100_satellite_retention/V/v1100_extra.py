"""Extra: co-motion criterion at d_GC and at pericentre; baryons-only Newtonian sigma."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from v1100_core import *
from v1100_q2q4 import m3

rows = load()
Mmw = 6e10
print("%-9s %8s %8s | %8s %8s | %7s %7s | %7s %7s" % ("nom", "gsmax/gh", "@peri", "fM_W", "fM_eq", "sN(U2)", "sN(U3)", "s_obs", "s_M3"))
for d in rows:
    a = d['rh_sph'] / 1e3; r12 = 4 / 3 * a
    out = []
    for U in (2, 3):
        Ms = 10**d['logMs'] * U / 2
        out.append(sigma_from_g(G * Mplum(r12, Ms, a) / r12**2, r12))
    Ms = 10**d['logMs']
    gsmax = gplum(a / np.sqrt(2), Ms, a)
    rat = []
    for R in (d['dGC'], d['rperi']):
        gbh = G * Mmw / R**2; rat.append(gsmax / (gbh + Vp_inv(gbh)))
    Mw = 3 * d['sig']**2 * r12 / G
    s3 = m3(d, 2, Mmw); Meq = 3 * s3**2 * r12 / G
    fW = Mplum(r12, Ms, a) / Mw; fE = Mplum(r12, Ms, a) / Meq
    print("%-9s %8.3f %8.3f | %8.3f %8.3f | %7.2f %7.2f | %7.2f %7.2f" % (d['nom'], rat[0], rat[1], fW, fE, out[0], out[1], d['sig'], s3))
print("fM = M*(<r12)/M(<r12): fraction of the host pull felt by the stars+charge system if held together")
