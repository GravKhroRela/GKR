from thermal import *
import sys
V0, zz, Mb = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
M0 = M200_of_Vmax(V0); Mz = hist_fakhouri(M0)(zz)
p, r200, c = nfw_at(Mz, zz)
print(f"V0={V0} z={zz} M200(z)={Mz:.2e} r200={r200:.1f} edge={edge(p,zz):.1f} NFW rho150={p.rho(0.15):.2e} M300={p.M(0.3):.2e} Vmax={vmax(p):.1f}")
T = Thermal(Mb, plummer_a(Mb), p.M(edge(p, zz)), zz, M200=Mz, verbose=False, box=float(sys.argv[4]), edge_mode=(sys.argv[5]=='1')).run()
print(T.diag())
for x in (0.1, 0.3, 1, 2, 3, 5, 8, 12, 20):
    if x < T.r[-1]: print(f"r={x:5.1f} lam={np.interp(x,T.r,T.lam):.3f} sig*^2 dlam={SIGS**2*np.interp(x,T.r,T.dlam):9.1f} M={np.interp(x,T.r,T.Mr):.3e} Meq={np.interp(x,T.r,T.Meq):.3e} g_N={G*np.interp(x,T.r,T.Mr)/x**2:8.1f}")
