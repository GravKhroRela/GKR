"""Q4: LMC pre-infall halo (NFW, DM14) at entry, polarised? + light-crossing depolarisation time."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1107/V")
from cosmo import *
C_KMS = 299792.458
KPC_KM = 3.0857e16
print("# LMC: M200, t_entry(Gyr ago), z, c, Vmax, R_edge, Vinf(Ksp), polarised?, lam at 5 kpc (relaxed, K_u)")
for M in (1.0e11, 1.4e11, 2.5e11):
    for t in (1.0, 2.0, 3.0):
        z = z_of_lookback(t)
        p, r200, c = nfw_at(M, z); R = edge(p, z); o = make(p, R, z, 500)
        Ks = o.K_spont(); f, u = o.minimise(K_U); lam = np.sin(np.pi * u / 2)**2
        i = np.searchsorted(o.r[:-1], 5.0)
        print(f"  {M:.1e} {t:3.1f} {z:5.3f} {c:5.2f} {vmax(p):6.1f} {R:6.1f} {vinf(Ks):6.1f} {'POL' if Ks > K_U else 'non'} lam5={lam[i]:.3f} lam(R/2)={lam[np.searchsorted(o.r[:-1], R/2)]:.2f}")
print("# light-crossing times r/c (kyr)")
for name, r in (("Carina r_J", 4.3), ("Draco r_J", 4.8), ("Fornax r_J", 10.7), ("LMC r_J(D=50)", 16.3), ("LMC pre-infall edge ~", 300.0)):
    print(f"  {name:22s} {r:6.1f} kpc  {r * KPC_KM / C_KMS / 3.156e7 / 1e3:8.1f} kyr")
# 1101 stopping length -> stopping time l/V for V = 300 km/s
for l in (95, 9.5, 0.95):
    print(f"  1101 stopping length {l:5.2f} kpc at 300 km/s: {l * KPC_KM / 300 / 3.156e7 / 1e6:8.2f} Myr")
