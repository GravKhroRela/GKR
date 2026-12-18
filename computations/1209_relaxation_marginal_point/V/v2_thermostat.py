"""Q2: thermostat. Bare deficit d (eps = -d), rotor temperature T."""
import numpy as np
from scipy.optimize import brentq
from rotors import make_spectrum, law, energy, logslope

LN2 = np.log(2)


def fT(T):
    """F''(0;T) exact: 1 - 3 T ln cosh(1/(3T))."""
    x = 1 / (3 * T)
    return 1 - 3 * T * (x + np.log1p(np.exp(-2 * x)) - LN2)


print("=== F''(0;T): exact vs 3 ln2 T ===")
for T in [0.01, 0.03, 0.05, 0.1, 0.2, 0.5, 1, 10]:
    dF = make_spectrum(T=T)
    num = dF(1e-7) / 1e-7
    print(f"T={T:5}: exact={fT(T):.6f} numeric={num:.6f} 3ln2T={3*LN2*T:.6f}")

print("\n=== T* : linear coefficient of the law = -d + 2f/(1+f) ===")
print(" d     T*_protocol=d/(3ln2)   T*_true (2f/(1+f)=d)   ratio")
Tstar = {}
for d in [0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 0.95]:
    Tt = brentq(lambda T: 2 * fT(T) / (1 + fT(T)) - d, 1e-4, 1e4)
    Tstar[d] = Tt
    print(f"{d:5}  {d/(3*LN2):.5f}               {Tt:.5f}                {Tt/(d/(3*LN2)):.3f}")
print("sup_T 2f/(1+f) = 1 (T -> inf): thermostat impossible for d >= 1")

z = np.concatenate([[0], np.geomspace(1e-7, 3.0, 2500)])


def analyse(d, T, label):
    dF = make_spectrum(T=T)
    g, _ = law(z, dF, -d)
    e = energy(z, g)
    neg = np.where(g[1:] < 0)[0]
    s = logslope(z[1:], g[1:]) if len(neg) == 0 else None
    out = f"d={d:5} T={T:.5f} [{label}]: "
    if len(neg):
        zmax = z[1:][neg].max()
        out += (f"g_N<0 for a up to {6*zmax:.4e} a0 -> spontaneous field; min e={e.min():.3e} a0^2 "
                f"at a={6*z[np.argmin(e)]:.4e}")
    else:
        # slope at a few accelerations
        aa = 6 * z[1:]
        pts = [1e-6, 1e-4, 1e-3, 1e-2, 1e-1]
        sl = [np.interp(p, aa, s) for p in pts]
        out += "g_N>0 everywhere; dln a/dln gN at a=" + ", ".join(
            f"{p:.0e}:{v:.3f}" for p, v in zip(pts, sl))
    print(out)
    return g


print("\n=== Law at T*_true and at T*_protocol ===")
for d in [0.01, 0.05, 0.1, 0.2, 0.3, 0.5]:
    analyse(d, Tstar[d], "true T*")
    analyse(d, d / (3 * LN2), "protocol T*")

print("\n=== Lowest temperature T_c with no spontaneous field (g_N > 0 for all a>0) ===")
zc = np.concatenate([[0], np.geomspace(1e-8, 3.0, 1500)])
for d in [0.01, 0.05, 0.1, 0.2, 0.3, 0.5]:
    def has_neg(T):
        g, _ = law(zc, make_spectrum(T=T), -d)
        return np.any(g[1:] < 0)
    lo, hi = Tstar[d] * 0.5, Tstar[d] * 20
    assert has_neg(lo) and not has_neg(hi)
    for _ in range(30):
        mid = np.sqrt(lo * hi)
        if has_neg(mid):
            lo = mid
        else:
            hi = mid
    Tc = hi
    g, _ = law(zc, make_spectrum(T=Tc * 1.001), -d)
    s = logslope(zc[1:], g[1:]); aa = 6 * zc[1:]
    pts = [1e-6, 1e-3, 1e-2, 1e-1]
    print(f"d={d}: T_c={Tc:.5f} (T_c/T*_true={Tc/Tstar[d]:.3f}); slopes at T_c: " +
          ", ".join(f"{p:.0e}:{np.interp(p,aa,s):.3f}" for p in pts) +
          f"; min slope over a<0.1 = {s[aa<0.1].min():.3f}, max = {s[aa<0.1].max():.3f}")

print("\n=== Low-acceleration exponent at T>0 with linear term exactly cancelled ===")
# d chosen = 2f/(1+f) at given T, check a ~ gN^p as a->0
for T in [0.01, 0.05]:
    f = fT(T); d = 2 * f / (1 + f)
    g, _ = law(z, make_spectrum(T=T), -d)
    s = logslope(z[1:], g[1:]); aa = 6 * z[1:]
    print(f"T={T}: d={d:.4f}; slopes at a=" + ", ".join(
        f"{p:.0e}:{np.interp(p,aa,s):.3f}" for p in [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1]))
