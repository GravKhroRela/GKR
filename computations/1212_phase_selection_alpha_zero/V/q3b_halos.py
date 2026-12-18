"""Q3(b): after crossing (Pi = 0), which virialised halos are polarisable?

Delta(r) = U1(q)/4piG - rho_c sigma*^2  (Pi = 0), with inherited charge = f_c x NFW,
q = f_c G M(<r)/r^2, rho_c = f_c rho_NFW. Hysteresis (appendix 'Selection'):
  birth (spontaneous)  Delta < -B_q,  coexistence Delta = 0,  return (A > 2B_q) Delta > +B_q,
  B_q = q^2/8piG.   Multiply everything by 4piG:
  4piG Delta = U1(q) - 4piG rho sigma^2 ;  4piG B_q = q^2/2.
Units: kpc, km/s, Msun.  Concentration: Dutton & Maccio 2014 (z = 0).
"""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6
A0 = 1.132e-10 * 3.0856776e19 / 1e6     # (km/s)^2/kpc
h = 0.677
RHO_CRIT = 277.536627 * h**2           # Msun/kpc^3

def U1(p):
    p = np.asarray(p, float); out = np.full_like(p, np.inf); ok = p <= A0
    s = np.sqrt(1 - p[ok] / A0)
    out[ok] = p[ok]**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
    return out

def mu(x): return np.log1p(x) - x / (1 + x)
def c200(M, dex=0.0): return 10**(0.905 - 0.101 * np.log10(M * h / 1e12) + dex)

class NFW:
    def __init__(s, M200, dex=0.0):
        s.M200 = M200; s.c = c200(M200, dex)
        s.R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1/3)
        s.rs = s.R200 / s.c; s.rhos = M200 / (4 * np.pi * s.rs**3 * mu(s.c))
    def rho(s, r): x = r / s.rs; return s.rhos / (x * (1 + x)**2)
    def M(s, r): return 4 * np.pi * s.rhos * s.rs**3 * mu(r / s.rs)
    def Rd(s, D): return brentq(lambda r: s.M(r) / (4/3*np.pi*r**3) - D * RHO_CRIT, 1e-3*s.rs, 50*s.R200)
    def vmax(s):
        r = np.logspace(-2, 0.5, 4000) * s.R200
        return np.sqrt(G * s.M(r) / r).max()

def from_M500(M500, dex=0.0):
    f = lambda lm: np.log10(NFW(10**lm, dex).M(NFW(10**lm, dex).Rd(500))) - np.log10(M500)
    return NFW(10**brentq(f, np.log10(M500) - 0.2, np.log10(M500) + 1.0), dex)

def terms(n, r, fc, sig):
    q = fc * G * n.M(r) / r**2
    gain = 4 * np.pi * G * fc * n.rho(r) * sig**2
    return U1(q) - gain, q**2 / 2      # 4piG Delta, 4piG B_q

def crit_M500(level, fc=0.843, sig=248.0, x=1.0, dex=0.0):
    """M500 at which 4piG(Delta - level*B_q) = 0 at r = x R500 (level 0 coex, -1 birth, +1 return)."""
    def f(lm):
        n = from_M500(10**lm, dex); r = x * n.Rd(500)
        d, b = terms(n, r, fc, sig)
        return d - level * b
    lo, hi = 10.5, 15.0
    if np.sign(f(lo)) == np.sign(f(hi)): return np.nan
    return 10**brentq(f, lo, hi)

def nowhere_M500(fc=0.843, sig=248.0, level=0, dex=0.0):
    def has(lm):
        n = from_M500(10**lm, dex); r = np.logspace(-2, np.log10(5 * n.R200), 4000)
        d, b = terms(n, r, fc, sig); return np.any(d - level * b < 0)
    lo, hi = 11.0, 15.0
    for _ in range(50):
        m = 0.5 * (lo + hi)
        if has(m): lo = m
        else: hi = m
    return 10**lo

print(f"a0 = {A0:.1f} (km/s)^2/kpc, rho_crit = {RHO_CRIT:.2f} Msun/kpc^3")
print("\n=== reference (f_c = 0.843, sigma* = 248, DM14 c, Pi = 0) ===")
for lev, lab in [(-1, 'birth (Delta=-B_q)'), (0, 'coexistence (Delta=0)'), (1, 'return (Delta=+B_q)')]:
    print(f"  at R500: M500 = {crit_M500(lev):.3e}  [{lab}]   "
          f"at 0.5 R500: {crit_M500(lev, x=0.5):.3e}   at R200-ish (1.5 R500): {crit_M500(lev, x=1.5):.3e}")
for lev, lab in [(-1, 'birth'), (0, 'coex'), (1, 'return')]:
    print(f"  largest M500 polarisable somewhere ({lab}): {nowhere_M500(level=lev):.3e}")

print("\n=== profile of Delta/(rho sigma^2) at R500 vs M500 ===")
for M5 in [1e12, 3e12, 5e12, 7e12, 1e13, 1.5e13, 2e13, 3e13, 1e14]:
    n = from_M500(M5); r = n.Rd(500)
    d, b = terms(n, r, 0.843, 248.0)
    gain = 4*np.pi*G*0.843*n.rho(r)*248.0**2
    q = 0.843 * G * n.M(r) / r**2
    print(f"  M500 = {M5:.1e}: R500 = {r:6.0f} kpc, q/a0 = {q/A0:.3f}, cost/gain = {(d+gain)/gain:.3f}, "
          f"B_q/gain = {b/gain:.3f}, polarisable(coex) = {d < 0}")

print("\n=== sensitivity of coexistence mass at R500 ===")
for fc in [0.839, 0.843, 1.0]:
    for sig in [235.0, 248.0, 260.0]:
        print(f"  f_c = {fc:.3f}, sigma* = {sig:.0f}: M500_coex(R500) = {crit_M500(0, fc, sig):.3e}, "
              f"nowhere = {nowhere_M500(fc, sig):.3e}")
for dex in [-0.11, 0.11]:
    print(f"  c200 shifted {dex:+.2f} dex: M500_coex(R500) = {crit_M500(0, dex=dex):.3e}, nowhere = {nowhere_M500(dex=dex):.3e}")

print("\n=== C2: galaxies V_f = 50-300 km/s (NFW with V_max = V_f, charge only) ===")
for Vf in [50, 100, 150, 200, 250, 300]:
    lm = brentq(lambda lm: NFW(10**lm).vmax() - Vf, 9, 15); n = NFW(10**lm)
    r = np.logspace(-1, np.log10(3 * n.R200), 3000)
    d, b = terms(n, r, 0.843, 248.0)
    neg = d < 0
    rin = r[neg].min() if neg.any() else np.nan; rout = r[neg].max() if neg.any() else np.nan
    negb = d + b < 0  # spontaneous birth
    rb = r[negb].max() if negb.any() else np.nan
    print(f"  V_f = {Vf:3d}: M200 = {n.M200:.2e}, R200 = {n.R200:5.0f} kpc; Delta<0 for r in [{rin:.2g}, {rout:.0f}] kpc "
          f"(= {rout/n.R200:.2f} R200); spontaneous birth out to {rb/n.R200:.2f} R200")
