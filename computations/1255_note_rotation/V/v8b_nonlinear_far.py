"""V1255 - Q5 continued: larger rigid shifts, and the frozen-carrier energy without any domain (u = 0)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
import lib_dipole as LD
exec(open('/home/claude/gkr/dossier_1255/V/v8_nonlinear.py').read().split("E0 = energy(0.0)")[0])
E0 = energy(0.0)
for Dk in (400, 450, 500, 600, 700, 800, 1000):
    E, EF, Eb, Er, lav = energy(Dk / U.Lkpc)
    print(f' D={Dk:5.0f} kpc: dE = {E-E0[0]:+.4e} E_u  (dEF {EF-E0[1]:+.3e}, dEb {Eb-E0[2]:+.3e}, dEr {Er-E0[3]:+.3e}) lam_mean(carriers) min {lav[dM>0].min():.3f} max {lav[dM>0].max():.3f}', flush=True)
P = m.energy(u, M, parts=True)
P0 = m.energy(np.zeros_like(u), M, parts=True)
print(f'energy of the centred domain e_D = {P["E"]:.5f} ; same frozen carriers with no domain (u=0): {P0["E"]:.5f} ; difference {P0["E"]-P["E"]:+.5f} E_u')
print('parts centred:', {k: round(v, 5) for k, v in P.items() if k in ("Eg", "EPi", "EF", "Ek", "Eb", "Er")})
print('parts u=0    :', {k: round(v, 5) for k, v in P0.items() if k in ("Eg", "EPi", "EF", "Ek", "Eb", "Er")})
