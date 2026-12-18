"""Checks of the hybrid function built from its definition."""
import numpy as np
from rar_core import (G_numeric, G_closed, F, dF, Wt_brute, Wt_prime,
                      hybrid_u, hybrid_u_exact, dG, model_log_gobs)

print("1) G closed form vs quadrature")
for y in [0.0, 0.01, 0.1, 0.3, 1.0, 3.0, -0.7]:
    print(f"   y={y:6.2f}  quad={G_numeric(y):.12e}  closed={float(G_closed(y)):.12e}")

print("\n2) convexity of F: min of F'' on a grid (numerical)")
y = np.linspace(-5, 5, 200001)
d2 = np.gradient(dF(y), y)
print(f"   min F''={d2.min():.3e} at y={y[np.argmin(d2)]:.4f}; F''(0)~{d2[100000]:.3e}")

print("\n3) W_t' from root finding vs finite difference of brute-force W_t")
for z in [0.05, 0.2785, 1.0, 3.0]:
    h = 1e-3
    wp = (Wt_brute(z + h)[0] - Wt_brute(z - h)[0]) / (2 * h)
    print(f"   z={z:6.4f}  W'(root)={Wt_prime(z):.6f}  W'(brute FD)={wp:.6f}")

print("\n4) control: a_rot = a0, g_N = a0  ->  a/a0")
u_ex = hybrid_u_exact(1.0)
u_tab = float(hybrid_u(np.array([1.0]))[0])
# direct: solve 12 W_t'(a/6) = 1 for a
from scipy.optimize import brentq
a_dir = brentq(lambda a: 12 * Wt_prime(a / 6.0) - 1.0, 0.5, 5.0, xtol=1e-14)
print(f"   exact (param)={u_ex:.6f}  table={u_tab:.6f}  direct W_t'={a_dir:.6f}  "
      f"(author: 1.671)")

print("\n5) asymptotes")
for x in [1e-6, 1e-4, 1e-2, 1e2, 1e4]:
    u = hybrid_u_exact(x)
    print(f"   x=g_N/a_rot={x:8.1e}  a/a_rot={u:.6e}  sqrt(x)={np.sqrt(x):.6e}  "
          f"x+1={x+1:.6e}")

print("\n6) table interpolation accuracy (max |dlog10|) on x in [1e-4,1e4]")
xs = np.logspace(-4, 4, 301)
ue = np.array([hybrid_u_exact(x) for x in xs])
print(f"   max |log10(table/exact)| = {np.max(np.abs(np.log10(hybrid_u(xs)/ue))):.2e}")

print("\n7) comparison of shapes at equal scale a (a_rot=a0=1.2e-10): log10(g_obs/g_bar)")
a = 1.2e-10
print("   log gbar     H1      M       S")
for lg in [-12, -11.5, -11, -10.5, -10, -9.5, -9, -8.5]:
    r = [model_log_gobs(m, np.array([lg]), a)[0] - lg for m in ("H1", "M", "S")]
    print(f"   {lg:6.1f}  {r[0]:7.4f} {r[1]:7.4f} {r[2]:7.4f}")
