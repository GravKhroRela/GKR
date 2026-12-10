"""Check: thickness of the K_u layer in ln r in an isothermal charge with a sharp wall (u=0 at R)."""
from lib1114 import *
Vinf = vinf(KU)
print(f"V_inf(K_u) = {Vinf:.2f} km/s ; V_inf(K_u/5) = {vinf(KU/5):.2f}")
for V in [30, 50, 100, 200]:
    R = 300.0
    o = core.cored_iso(V, 0.5, R, n=900, relaxed=True)
    for K in [KU, KU / 5]:
        f, u = o.minimise(K)
        lam = np.sin(np.pi * np.append(u, 0) / 2)**2
        r = o.r
        i = np.where((lam < 0.9) & (r > 1))[0][0]
        D = np.log(R / r[i])
        print(f"V={V:4d} K/KU={K/KU:.1f}: Delta(lam=0.9)={D:.3f}  Delta*V/V_inf={D*V/vinf(K):.2f}  lam_max={lam.max():.3f}")
# slab analytic: lam = tanh^2(pi k x/2), k = V/(pi r V_inf) -> x_0.9 = 1.16/k = 3.64 r V_inf / V
print("slab analytic coefficient (lam=0.9):", 2 * np.arctanh(np.sqrt(0.9)) / np.pi * np.pi)
