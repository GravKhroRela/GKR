from thermal import *
for n in (180, 260, 500):
    p, r200, c = nfw_at(1.8e9, 3.05); R = edge(p, 3.05)
    T = Thermal(2.9e5, 0.22, p.M(R), 3.05, M200=1.8e9, n=n).run(nit=80)
    d = T.diag(); print(n, f"rho150={d['rho150']:.3e} M300={d['M300']:.3e} Vmax={d['Vmax']:.1f} rh={d['rh']:.2f} Ksp/Ku={T.Ksp/K_U:.2f}")
