"""Q2: threshold halo (K_sp = K_u) for isolated NFW (DM14 c(M,z)) at z = 0,1,2,3,4."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1107/V")
from cosmo import *
def Ksp(M, z, cfac=1.0):
    p, r200, c = nfw_at(M, z); 
    if cfac != 1.0: p, r200, c = nfw_at(M, z, c * cfac)
    return make(p, edge(p, z), z, 400).K_spont(), p, r200, c
print("# z  M200*  c  r200  R_edge  Vmax*  V200   [Vmax* for c x10^-0.11, x10^+0.11] ; Vmax* for Vinf=12,20")
for z in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0):
    out = []
    for cf in (1.0, 10**-0.11, 10**0.11):
        lM = brentq(lambda l: np.log(Ksp(10**l, z, cf)[0] / K_U), 7, 12, xtol=1e-4)
        K, p, r200, c = Ksp(10**lM, z, cf); out.append((10**lM, c, r200, edge(p, z), vmax(p), np.sqrt(G * 10**lM / r200)))
    alt = []
    for Vi in (12.0, 20.0):
        Kt = K1 * Vi**2
        lM = brentq(lambda l: np.log(Ksp(10**l, z)[0] / Kt), 6, 13, xtol=1e-4)
        alt.append(vmax(Ksp(10**lM, z)[1]))
    M, c, r2, R, vm, v2 = out[0]
    print(f"{z:3.1f} {M:.2e} {c:5.2f} {r2:6.1f} {R:6.1f} {vm:5.1f} {v2:5.1f}   [{out[1][4]:5.1f}, {out[2][4]:5.1f}]  ; Vinf12 {alt[0]:5.1f} Vinf20 {alt[1]:5.1f}")
