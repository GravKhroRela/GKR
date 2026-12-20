"""V1255 - Q2 (dwarfs): does a rotation-supported domain with a lam~1 core exist for a small galaxy?
Plummer baryons M_b, r_b ; stock calibrated on the law at R*; case D (zeta=0.16); k in the 1247 window.
usage: v10_dwarf.py Mb_msun rb_kpc Rstar_kpc k"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np, time
import lib1255
Mb, rb, Rs, k = (float(a) for a in sys.argv[1:5])
lib1255.MB = Mb * lib1255.MSUN; lib1255.RB_KPC = rb
from lib1255 import *
from lib_fp import fixed_point
from v2_profile import diagnostics, initial
from v3_radial import radial
import lib_dipole as LD
U = Units(k)
r = np.unique(np.concatenate([np.arange(0, 60, 0.05), np.arange(60, 1500, 1.0), np.geomspace(1500, 4000, 150)]))
x = r / U.Lkpc
m = Model('D', k=k, x=x)
xs = Rs / U.Lkpc; Mt = xs**2 * w_law(U.yb(xs))[0]
print(f'M_b={Mb:.1e} r_b={rb} R*={Rs} k={k}: stock M_c = {U.msun(Mt):.3e} Msun, L={U.Lkpc:.0f} kpc', flush=True)
for R50 in (100, 200, 300, 450):
    t0 = time.time()
    u0 = initial(m, Mt, R50=R50, W=0.15 * U.Lkpc)[0]
    try:
        u, M = fixed_point(m, u0, Mt, nit=80)
    except Exception as e:
        print('  fail', e); continue
    D = diagnostics(m, u, M, Mt); P = D['P']
    gmax = np.max(np.abs(m.grad(u, M)[0][:-1]))
    lam = D['lam']; lamc = np.interp(D['Rc'], r, lam); lam0 = lam[0]
    print(f'  init R50={R50}: p={P["p"]:.4f} d={P["d"]:.4f} Rc={D["Rc"]:.2f} lam(0)={lam0:.4f} lam(Rc)={lamc:.4f} R90={D["R90"]:.1f} R50={D["R50"]:.1f} R10={D["R10"]:.1f} |grad_u|={gmax:.1e} [{time.time()-t0:.0f}s]', flush=True)
    if gmax < 1e-8:
        np.savez(f'prof_dwarf_{Mb:.0e}_k{k}.npz', x=x, u=u, M=M, Mtot=Mt)
        # law over the carriers
        sel = (r > 0.5) & (r < D['Rc'])
        print(f'     max |dg| over 0.5-Rc: {100*np.max(np.abs(D["dg"][sel])):.1f}%  ; V_law flat {(G*Mb*MSUN*A0)**0.25/1e3:.1f} km/s', flush=True)
