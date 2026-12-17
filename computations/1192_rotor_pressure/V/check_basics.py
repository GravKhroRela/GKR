"""Basic checks: law, Theta asymptotics, Plummer singular shell, exact
point-mass + SIS solution."""
import numpy as np
from core import G, A0, law_p, law_Vpp, Baryons

print(f"a0 = {A0:.4f} (km/s)^2/kpc")
pm = Baryons("point", 6e10)
print(f"point mass 6e10: r_b = {pm.rb:.4f} kpc, V_f = {pm.Vf:.3f} km/s "
      "(PDF: 8.5954, 173.273)")

# law: residual and small-b expansion
b = np.logspace(-6, 6, 25)
p = law_p(b)
from core import law_t
t = law_t(b)
res = 2 * t**2 * (2 - t) / (1 - t) - b
print("max |V'(p)-b|/b (t form) =", np.max(np.abs(res) / b))
for bb in [1e-4, 1e-2]:
    print(f"b={bb}: p={law_p(bb):.8e}  sqrt(b)-3b/8={np.sqrt(bb)-3*bb/8:.8e}")

# g_law expansion for point mass: g r_b^2/(GM) vs 1/r + 5/(8 r^2)
for x in [10, 30, 100]:
    r = x * pm.rb
    gl = float(pm.g_law(r) / A0)
    print(f"r={x} r_b: g_law/a0 = {gl:.8e}, 1/r+5/(8r^2) = {1/x+5/(8*x*x):.8e}")

# Theta asymptotics: Theta/(V_f^2/2) - 1 versus r/r_b
print("\nTheta / (V_f^2/2) for point mass:")
for x in [0.1, 0.3, 1, 2, 3, 5, 10, 30, 100, 1000]:
    r = x * pm.rb
    th = pm.theta(r)
    print(f"  r/r_b={x:7.1f} (r={r:8.2f} kpc)  Theta/(Vf^2/2) = {th/(pm.Vf**2/2):.6f}"
          f"  sigma={np.sqrt(th):8.2f} km/s   (Theta-Vf^2/2)/(Vf^2/2)*(r/r_b)^2 ="
          f" {(th/(pm.Vf**2/2)-1)*x*x:.4f}")
# small-r behaviour: Theta ~ r_b^4 V_f^2/(32 r^3)?
for x in [0.01, 0.03]:
    r = x * pm.rb
    print(f"  small r: r/r_b={x}: Theta/(Vf^2 r_b^3/(32 r^3)) = "
          f"{pm.theta(r)/(pm.Vf**2/(32*x**3)):.5f}")

# Plummer a = 3 kpc
pl = Baryons("plummer", 6e10, 3.0)
rmax = 3.0 / np.sqrt(2)
print(f"\nPlummer a=3: b_max = {float(pl.b(rmax)):.4f} at r = {rmax:.4f} kpc")
for r in [0.05, 0.2, 0.5, 1, 2, 2.1, 2.12, 2.13, 2.2, 3, 5, 10, 20, 50, 100, 300, 500]:
    th = pl.theta(r)
    print(f"  r={r:7.2f}  b={float(pl.b(r)):9.4f}  p={pl.p(r):.5f}  sigma=sqrt(Theta)="
          f"{np.sqrt(th):12.2f} km/s  Theta/(Vf^2/2)={th/(pl.Vf**2/2):.4g}")

# Exact solution: point mass + Theta = const = Vf^2/2 => total M = Vf^2 r / G
# check hydrostatics: rho_c = Vf^2/(4 pi G r^2), M_c = (Vf^2 r - GM)/G
Vf2 = pm.Vf**2
for r in [20.0, 50.0]:
    rho = Vf2 / (4 * np.pi * G * r**2)
    drho = -2 * rho / r
    g = pm.gb(r) + (Vf2 * r - pm.GM) / r**2
    print(f"exact SIS+point: r={r}: (Vf^2/2) drho/dr + rho g = "
          f"{float((Vf2/2)*drho + rho*g):.3e} (scale {float(rho*g):.3e})")
