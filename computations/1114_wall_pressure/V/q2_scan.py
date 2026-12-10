"""Q2/Q3 analytic scan: layer position, displaced charge and V_c bump vs V, inventories Kravtsov (x1) and article (x2, ~ mergers)."""
from lib1114 import *
import halo as H

def inventory(Mb, fac):
    h = Halo.__new__(Halo)
    h.Mb = Mb; h.M200 = fac * H.M200_of_Mb(Mb); h.c = H.c200_DM14(h.M200)
    h.R200 = (3 * h.M200 / (4 * np.pi * 200 * H.RHOCRIT))**(1/3); h.rs = h.R200 / h.c
    m = lambda x: np.log(1 + x) - x / (1 + x)
    h.rhos = h.M200 / (4 * np.pi * h.rs**3 * m(h.c)); h.a = 2.0 * (Mb / 1e10)**0.3
    h.Rw = brentq(lambda r: h.rho_c(r) - 12.55 * RHOBAR, h.rs, 100 * h.R200)
    h.Mc_tot = h.Mc(h.Rw)
    rA = brentq(lambda r: h.Mlaw(r)[0] - h.Mc_tot, 0.1, 1e5)
    return h, rA

def cfac(V):   # layer coefficient in ln r (lam = 0.9) from q0_layer: ~4.4 for V >= 100, larger for dwarfs
    return 4.4 if V >= 100 else 4.4 + (100 - V) / 50 * 1.0

if __name__ == "__main__":
    for fac in [1, 2, 4]:
        print(f"\n=== inventory: M200 x{fac} (Kravtsov 2018 SHMR; x2 = article's r_ex; x4 = large merged domain) ===")
        print(" V   Mb       M_dom    R_wall  r_ex | K: Delta  r_b    r_A   r_b*  bump(r_b*) | K/5: Delta r_b   r_b*  bump")
        for V in [20, 30, 50, 75, 100, 150, 200, 300]:
            Mb = Mb_of_V(V)
            h, rex = inventory(Mb, fac)
            rA = np.sqrt(G * h.Mc_tot / A0)
            row = f"{V:3d} {Mb:8.2e} {h.Mc_tot:8.2e} {h.Rw:6.0f} {rex:6.0f} |"
            for K in [KU, KU / 5]:
                D = cfac(V) * vinf(K) / V
                rb = rex * np.exp(-D); rbs = max(rb, rA)
                Ml = h.Mlaw(rbs)[0]; Mbr = h.Mbar(rbs)
                bump = np.sqrt((h.Mc_tot + Mbr) / (Ml + Mbr))
                row += f" {D:5.2f} {rb:6.1f} {rA:5.1f} {rbs:6.1f} {bump:5.2f} |" if K == KU else f" {D:5.2f} {rb:6.1f} {rbs:6.1f} {bump:5.2f}"
            print(row)
