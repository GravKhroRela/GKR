"""Q5: LMC with per-domain support. Literature inputs (stated in report):
M* = 2.7e9 (van der Marel+2002/2009), HI 4.4e8 x1.33 He (Staveley-Smith+2003) -> Mb = 3.3e9 ; exp. disc R_d = 1.5 kpc ;
V_c(8.7 kpc) = 91.7 +- 18.8 (van der Marel & Kallivayalil 2014) ; d = 49.6 kpc (Pietrzynski+2019) ;
V = 321 +- 24 km/s, v_r ~ 64, v_t ~ 314 (Kallivayalil+2013) ; M_tot = 1.38e11 (Erkal+2019), 1.5e11 (Vasiliev+2021) ;
reflex 32 +- 4 km/s (Petersen & Penarrubia 2021)."""
import sys; sys.path.insert(0, '.')
import numpy as np
from v1101_core import *

Mb, Rd = 3.3e9, 1.5
def Mb_L(r): x = r / Rd; return Mb * (1 - (1 + x) * np.exp(-x))
r = np.logspace(-2, 2.5, 3000)
gb, p, Mc, rho = law_profile(r, Mb_L)
Vc = np.sqrt((gb + p) * r)
print(f'LMC isolated law: V_c(8.7 kpc) = {np.interp(8.7, r, Vc):.1f} km/s (obs 91.7+-18.8); V_f=(G Mb a0)^1/4 = {(G*Mb*A0)**0.25:.1f}')
for R in [5, 10, 20, 50, 87]:
    print(f'   M_c(<{R} kpc) = {np.interp(R, r, Mc):.2e}, M_tot = {np.interp(R, r, Mc)+Mb_L(R):.2e}')

# host (same as q4)
rg = np.logspace(-1, 3, 3000)
gbh = G * 6e10 / rg**2; ph = Vp_inv(gbh); gh = gbh + ph
Mch = rg**2 * ph / G; rhoh = np.gradient(Mch, rg) / (4 * np.pi * rg**2)
Phi = np.concatenate([[0], np.cumsum(0.5 * (gh[1:] + gh[:-1]) * np.diff(rg))])
Ph = lambda x: np.interp(x, rg, Phi); rh = lambda x: np.interp(x, rg, rhoh)
d0, V0, vt0 = 49.6, 321.0, 314.0
E = 0.5 * V0**2 + Ph(d0); Lz = d0 * vt0
ds = np.linspace(150, 50, 201)
V = np.sqrt(2 * (E - Ph(ds))); vr = np.sqrt(np.maximum(V**2 - (Lz / ds)**2, 1e-6))
Mt = rg**0 ; 
print(f'\norbit: V(150)={V[0]:.0f}, V(100)={np.interp(100, ds[::-1], V[::-1]):.0f}, V(50)={V[-1]:.0f} km/s ; host V_c(50)={np.sqrt(np.interp(50,rg,gh)*50):.0f}')

def restoring(mode):
    res = np.zeros_like(r)
    for i, ri in enumerate(r):
        if mode == 'dust':
            res[i] = 2 * rho[i] * G * (Mc[i] + Mb_L(ri)) / ri
        else:
            rr = ri * np.logspace(0, 3, 300)
            f = G * Mb_L(rr) / rr**2 - Vp(np.minimum(G * Mc[i] / rr**2, 0.999 * A0))
            res[i] = 2 * rho[i] * ri * max(f.max(), 0) if mode == 'pd_force' else rho[i] * max(np.trapezoid(f, rr), 0)
    return res
dt = np.abs(np.diff(ds)) / vr[1:]
for mode in ['dust', 'pd_force', 'pd_energy']:
    res = restoring(mode)
    rd_hist = []; rdmin = 1e9
    for dd, VV in zip(ds, V):
        P = rh(dd) * VV**2
        ok = np.where(res >= P)[0]
        rd = r[ok.max()] if len(ok) else 0.0
        rdmin = min(rdmin, rd); rd_hist.append(rdmin)
    rd_hist = np.array(rd_hist)
    Matt = np.interp(rd_hist, r, Mc) + Mb_L(rd_hist)
    # tidal truncation (Jacobi radius, point-mass approx with host M(<d))
    Mhost = np.interp(ds, rg, gh) * ds**2 / G
    w = 1 / ds[1:]**2 * dt
    for Mfull in [1.4e11, 1.0e11]:
        ratio = np.sum(Matt[1:] * w) / (Mfull * np.sum(w))
        if Mfull == 1.4e11:
            print(f'\n[{mode}] r_d at d=150/100/75/50: ' + ', '.join(f'{np.interp(x, ds[::-1], rd_hist[::-1]):.2f}' for x in [150, 100, 75, 50]) +
                  f' kpc ; M_att(50) = {Matt[-1]:.2e}')
        print(f'   M_full={Mfull:.1e}: <M_att>/M_full = {ratio:.3f} -> reflex = {21*ratio:.1f}-{25*ratio:.1f} km/s')
# what r_d would be needed for 20 km/s
for Mfull in [1.4e11, 1.0e11]:
    Mneed = 20 / 23 * Mfull
    rneed = np.interp(Mneed, Mc + Mb_L(r), r)
    print(f'needed for 20 km/s with M_full={Mfull:.1e}: M_att = {Mneed:.2e} -> r_d = {rneed:.0f} kpc (law profile)')
Mh50 = np.interp(50, rg, gh) * 50**2 / G
for M in [1e10, 1.2e11]:
    print(f'Jacobi radius at d=50 for M_LMC={M:.1e}: {50*(M/(3*Mh50))**(1/3):.1f} kpc (M_MW(<50)={Mh50:.2e})')
