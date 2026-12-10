"""Q4: SPARC-like systems (Mb >= 1e8) in the thermalised polarised equilibrium: is V_c(r) at the law?"""
from thermal import *
from common import Vp_inv
def law_V(r, Mb, ab):
    gb = G * plummer_M(r, Mb, ab) / r**2
    return np.sqrt(r * (gb + np.array([Vp_inv(x) for x in np.atleast_1d(gb)])))
print("# Mb a Vmax0(LCDM) | Ksp/Ku -> | held/Mc rh | V_c / V_law at r = 1,2,5,10,20,40,80 kpc | V_law(10)")
for Mb, ab, V0 in ((1e8, 1.0, 50), (1e8, 1.0, 70), (1e9, 2.0, 80), (1e9, 2.0, 110), (1e10, 4.0, 120), (1e10, 4.0, 160), (5e10, 6.0, 200)):
    M0 = M200_of_Vmax(V0)
    o, T = equilibrium(Mb, ab, M0, 0.0)
    rr = np.array([1, 2, 5, 10, 20, 40, 80.0])
    if not o["pol"]:
        print(f"{Mb:.0e} {ab} {V0} | {o['Ksp0']:.2f} non-pol"); continue
    Mc = np.interp(rr, T.r, T.Mr)
    Vc = np.sqrt(G * (Mc + plummer_M(rr, Mb, ab)) / rr)
    VL = law_V(rr, Mb, ab)
    lam = np.interp(rr, T.r, T.lam, right=0)
    print(f"{Mb:.0e} {ab} {V0:3d} | {o['Ksp0']:5.2f}->{o['Ksp1']:5.2f} | {o['held']/o['Mc']:4.2f} {o['rh']:5.2f} | " + " ".join(f"{x:5.2f}" for x in Vc / VL)
          + f" | Vlaw(10)={VL[3]:5.1f} Vmax_eq={o['Vmax']:5.1f} R={o['R']:5.0f} lam(r)=" + ",".join(f"{x:.2f}" for x in lam), flush=True)
