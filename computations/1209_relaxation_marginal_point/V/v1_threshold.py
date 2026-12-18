"""Q1: threshold, spontaneous field, vacuum energy, Milgrom breakdown; dependence on rotor curvature."""
import numpy as np
from scipy.optimize import brentq
from rotors import G0, dG0, make_spectrum, law, energy, logslope, C

print("=== 0. Check closed form of G and series of W_t ===")
dF = make_spectrum()
# closed form check
for y in [1e-3, 0.05, 0.3, 2.0]:
    from scipy.integrate import quad
    num = 3 * quad(lambda D: D * (D - np.sqrt(D * D + y * y)), 0, C, epsabs=1e-15, limit=200)[0]
    print(f"y={y:g}: G quad={num:.12e} closed={G0(y):.12e}  dF num={dF(y):.12e} closed={y+dG0(y):.12e}")
print("F''(0) numeric (dF(1e-7)/1e-7) =", dF(1e-7) / 1e-7, " (closed form: 1 - 3c = 0)")

# W_t'(z) = z - y*; series W_t = z^3 - 45/8 z^4 -> W' = 3 z^2 - 45/2 z^3
zs = np.array([1e-4, 3e-4, 1e-3, 3e-3, 1e-2])
g, ys = law(zs, lambda y: y + dG0(y), 0.0)
Wp = zs - ys
c2 = Wp / zs**2
print("W'/z^2 :", c2, "-> 3")
print("(W'/z^2 - 3)/z :", (c2 - 3) / zs, "-> -45/2 = -22.5")
# large z asymptote
for zz in [10, 100, 1000]:
    g1, y1 = law(np.array([zz]), lambda y: y + dG0(y), 0.0)
    print(f"z={zz}: 12 W' - a = {g1[0]-6*zz:.6f}  (asymptote -1 = -a0 ?)")

print("\n=== 1. Spontaneous field for eps<0 (zeta<1) ===")
z = np.concatenate([[0], np.geomspace(1e-7, 5.0, 5000)])
g0, _ = law(z, lambda y: y + dG0(y), 0.0)
for eps in [-0.001, -0.01, -0.05, -0.1, -0.3, -0.6, -0.9]:
    g = g0 + 6 * eps * z
    e = energy(z, g)
    # root of g(a)=0 for a>0
    i = np.where((g[1:-1] < 0) & (g[2:] >= 0))[0]
    if len(i):
        k = i[0] + 1
        f = lambda zz: law(np.array([zz]), lambda y: y + dG0(y), eps)[0][0]
        zr = brentq(f, z[k], z[k + 1])
        asp = 6 * zr
        emin = e.min()
        print(f"eps={eps:+.3f}: a_sp/a0={asp:.6f}  |eps|={-eps:.6f} ratio={asp/(-eps):.4f}  "
              f"e_vac/a0^2={emin:.4e}  -|eps|^3/6={-(-eps)**3/6:.4e} ratio={emin/(-(-eps)**3/6):.4f}"
              f"  slope dg/da at a_sp={np.interp(zr,z,np.gradient(g,6*z)):.5f}")
    else:
        print(f"eps={eps}: no spontaneous root in range")

print("\n=== 2. eps>0 (zeta>1): where Milgrom disappears (a_eps/a_Milgrom(eps=0) at same g_N) ===")
from scipy.optimize import brentq as _bq
def a_of_g(gt, eps):
    f = lambda zz: law(np.array([zz]), lambda y: y + dG0(y), eps)[0][0] - gt
    return 6 * _bq(f, 0.0, 10.0, xtol=1e-300, rtol=1e-14)
for eps in [1e-4, 1e-3, 1e-2, 0.05, 0.1]:
    for thr in [0.9, 0.5]:
        h = lambda lg: a_of_g(10**lg, eps) / a_of_g(10**lg, 0.0) - thr
        try:
            lg = _bq(h, -14, 0)
        except ValueError:
            print(f"eps={eps:g}: ratio {thr} not reached for gN<a0 (high-acc factor zeta)"); continue
        gN = 10**lg
        print(f"eps={eps:g}: a/a_Milgrom={thr} at gN={gN:.3e} a0 -> gN/eps^2={gN/eps**2:.3f};"
              f" a={a_of_g(gN,eps):.3e} a0 -> a/eps={a_of_g(gN,eps)/eps:.3f}")
# leading-order analytic: g = eps a + a^2 -> ratio 0.9 at x=g/eps^2 solving (-1+sqrt(1+4x))/(2 sqrt x)=0.9
x = _bq(lambda x: (-1+np.sqrt(1+4*x))/(2*np.sqrt(x)) - 0.9, 1e-6, 1e6)
print("leading-order analytic: ratio 0.9 at gN/eps^2 =", x)
x = _bq(lambda x: (-1+np.sqrt(1+4*x))/(2*np.sqrt(x)) - 0.5, 1e-6, 1e6)
print("leading-order analytic: ratio 0.5 at gN/eps^2 =", x)

print("\n=== 3. Does the threshold depend on the rotors? add curvature f to F ===")
for fcur in [0.0, 0.05, 0.2, 0.5]:
    dFf = lambda y, f=fcur: y + dG0(y) + f * y
    zz = np.array([1e-6])
    gg, _ = law(zz, dFf, 0.0)
    lin = gg[0] / (6 * zz[0])  # linear coefficient of g_N in a at eps = 0
    print(f"f={fcur}: linear coeff at eps=0 = {lin:.6f} ; predicted 2f/(1+f) = {2*fcur/(1+fcur):.6f}"
          f" -> threshold zeta_c = {1-lin:.6f}")
