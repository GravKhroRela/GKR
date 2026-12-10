"""Q2 (A1): thermalised equilibrium along mean LCDM histories (Fakhouri 2010), charge = LCDM mass inside the
coexistence edge at each z (accreted charge retained, as collisions thermalise it)."""
from thermal import *
print("# V0 Mb  z  | Ksp/Ku(NFW) pol | rho150 [NFW] (1e8) | M300 [NFW] (1e6) | Vmax [NFW] | held/Mc | rh(kpc) | lam(1kpc) | dE/M (km/s)^2 -> sqrt")
for V0 in (25, 30, 40, 60):
    M0 = M200_of_Vmax(V0); Mz = hist_fakhouri(M0)
    for Mb in (1e5, 1e6, 1e7, 1e8):
        for z in (6, 4, 3, 2, 1, 0.5, 0):
            o, T = equilibrium(Mb, plummer_a(Mb), Mz(z), z)
            if not o["pol"]:
                print(f"{V0:3d} {Mb:.0e} {z:3.1f} | {o['Ksp0']:5.2f} non-pol | NFW rho150={o['nfw_rho150']/1e8:6.2f} M300={o['nfw_M300']/1e6:6.1f} Vmax={o['nfw_Vmax']:5.1f}", flush=True)
                continue
            print(f"{V0:3d} {Mb:.0e} {z:3.1f} | {o['Ksp0']:5.2f} POL->{o['Ksp1']:5.2f} | {o['rho150']/1e8:6.2f} [{o['nfw_rho150']/1e8:5.2f}] | {o['M300']/1e6:7.1f} [{o['nfw_M300']/1e6:6.1f}] | "
                  f"{o['Vmax']:5.1f} [{o['nfw_Vmax']:5.1f}] | {o['held']/o['Mc']:4.2f} | {o['rh']:5.2f} | {o['lam1']:4.2f} | {o['dE_per_M']:8.0f} -> {np.sqrt(max(o['dE_per_M'],0)):5.0f}", flush=True)
