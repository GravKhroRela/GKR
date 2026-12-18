"""V-1207 step 1: model checks, no-halo fit of a_rot (H1, Upsilon fixed), Q1 analytic shift."""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1207/V")
sys.dont_write_bytecode = True
import v1207_core as C

print("== 1. model checks")
for y in [0.0, 0.01, 0.1, 0.3, 1.0, 3.0, -0.7]:
    print(f"  G({y:5.2f}) quad={C.G_quad(y): .10e} closed={C.G_closed(y): .10e}")
for z in [0.05, 0.3, 1.0, 3.0]:
    h = 1e-4
    fd = (C.Wt_brute(z + h) - C.Wt_brute(z - h)) / (2 * h)
    y = C.brentq(lambda t: C.z_of_y(t) - z, -50, 50)
    print(f"  z={z:4.2f}  W'(envelope=F'(y*))={C.Fp(y):.6f}  W'(brute FD)={fd:.6f}")
print("  control a_rot=a0, g_N=a0 -> a/a0 =", C.a_of_gN(C.A0, C.A0) / C.A0, " exact:", C.a_exact(C.A0, C.A0) / C.A0)
for x in [1e-6, 1e-3, 1e-1, 1, 10, 1e3]:
    print(f"  x=g_N/a_rot={x:8.1e}  a/a_rot={C.a_of_gN(x, 1.0):.6e}  sqrt(x)={np.sqrt(x):.6e}  slope dln a/dln gN={C.slope(x, 1.0):.4f}")

print("\n== 2. SPARC selection and no-halo fit (H1, Yd=0.5, Yb=0.7)")
names, R, gobs, gbar, sobs, tab = C.load_points()
print(f"  points={len(gobs)}  galaxies={len(set(names))}")
arot, sint, lnL = C.fit(gbar, gobs, sobs)
print(f"  a_rot = {arot:.4e} m/s^2 ({arot/C.A0:.3f} a0)   sigma_int = {sint:.4f} dex   lnL = {lnL:.2f}")
res = np.log10(gobs) - np.log10(C.a_of_gN(gbar, arot))
print(f"  residual median {np.median(res):+.4f}  std {np.std(res):.4f}")
np.save("/home/claude/gkr/dossier_1207/V/arot_fit.npy", np.array([arot, sint, lnL]))

print("\n== 3. Q1: shift of RAR in g_bar if g_N = (1+f) g_bar")
print("  Delta(g_bar,f) = log10 a((1+f)g_bar) - log10 a(g_bar)  ~ s(g_N) log10(1+f), s in [1/2,1]")
print("  deep regime: a = sqrt(a_rot g_N)  =>  Delta = 0.5 log10(1+f)  (equivalent to a_rot -> (1+f) a_rot)")
for lg in [-12.0, -11.5, -11.0, -10.5, -10.0, -9.5, -9.0]:
    gb = 10 ** lg
    s = C.slope(gb, arot)
    fmax = C.brentq(lambda f: np.log10(C.a_of_gN((1 + f) * gb, arot) / C.a_of_gN(gb, arot)) - 0.03, 1e-6, 10)
    fm5 = C.brentq(lambda f: np.log10(C.a_of_gN((1 + f) * gb, arot) / C.a_of_gN(gb, arot)) - 0.05, 1e-6, 10)
    print(f"  log g_bar={lg:6.1f}  slope={s:.3f}  f_max(0.03 dex)={fmax:.3f}  f_max(0.05 dex)={fm5:.3f}"
          f"  shift for f=0.1/0.3/1: {np.log10(C.a_of_gN(1.1*gb,arot)/C.a_of_gN(gb,arot)):.3f}/"
          f"{np.log10(C.a_of_gN(1.3*gb,arot)/C.a_of_gN(gb,arot)):.3f}/{np.log10(C.a_of_gN(2*gb,arot)/C.a_of_gN(gb,arot)):.3f}")
print(f"  analytic deep limit f_max(0.03) = 10^0.06 - 1 = {10**0.06-1:.4f} ; Newtonian limit = 10^0.03 - 1 = {10**0.03-1:.4f}")
print(f"  analytic deep limit f_max(0.05) = 10^0.10 - 1 = {10**0.10-1:.4f}")
print("  NB: a CONSTANT f in the deep regime is exactly degenerate with a_rot (a_rot_fit = (1+f) a_rot_true);")
print("      only the radial/galaxy-to-galaxy VARIATION of f is observable without an independent a_rot.")
