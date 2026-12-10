"""Q1 analytic: pocket radius from the rim balance  V(q_b)/(4 pi G) = P_u,
P_u = K u'^2/2 at the charge edge ~ K/(2 r_b^2) + Pi(1) (= D/2, penalty floor), q_b = G M_dom / r_b^2.
Small-q, geometric term only: r_b/r_ex = [V V_N(r_ex) / (sqrt3 pi sig* V_inf)]^(1/2)."""
from lib1114 import *
from q2_scan import inventory
from scipy.optimize import brentq
Dp = core.DPEN
def Vfun(q):     # calV(q) = int_0^q V'(p) dp
    x = np.linspace(0, q, 400); return np.trapezoid(Vp(x), x)
if __name__ == "__main__":
  print(f"D = {Dp:.3e} Msun(km/s)^2/kpc^3 ; crossover K/D = r^2: r* = {np.sqrt(KU/Dp):.0f} kpc (K_u), {np.sqrt(KU/5/Dp):.0f} (K_u/5)")
  print(f"max rim support V(a0)/4piG = {Vfun(0.999*A0)/FOURPIG:.3e}; P_u=K_u/2r^2 reaches it at r = {np.sqrt(KU/2/(Vfun(0.999*A0)/FOURPIG)):.2f} kpc")
  print(f"penalty floor alone: q_b = {brentq(lambda q: Vfun(q)/FOURPIG - Dp/2, 1e-3, 0.99*A0):.1f} (km/s)^2/kpc")
  print("fac  V  K/KU | r_ex  formula r_b (small q)  full r_b (V exact, +floor, +g_b neglected)  bump=sqrt(r_ex/r_b)")
  for fac in [1, 2, 4]:
      for K in [KU, KU / 5, KU / 25, KU / 100, KU / 1000, 0.0]:
          for V in [30, 50, 100, 200]:
              Mb = Mb_of_V(V); h, rex = inventory(Mb, fac); R = min(rex, h.Rw); Md = h.Mc_tot
              VN = np.sqrt(G * Mb / R)
              rb0 = R * np.sqrt(V * VN / (np.sqrt(3) * np.pi * SIGS * vinf(K)))
              f = lambda rb: Vfun(min(G * Md / rb**2, 0.999 * A0)) / FOURPIG - (K / (2 * rb**2) + Dp / 2)
              rr = np.geomspace(R, 0.3, 600); fv = np.array([f(x) for x in rr])
              ok = np.where(fv >= 0)[0]
              rb = rr[ok[0]] if len(ok) else np.nan     # first radius (from outside) where the rim can hold the pressure
              print(f"{fac:2d} {V:4d} {K/KU:6.3f} | {R:5.0f}  {min(rb0,R):7.1f}   {rb:7.1f}   bump {np.sqrt(R/min(rb,R)):4.2f}   q_b/a0 {min(G*Md/rb**2,A0)/A0:.3f}")
  