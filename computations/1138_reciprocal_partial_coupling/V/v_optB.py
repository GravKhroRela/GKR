"""Option B: free vacuum, X = P_vac + k P_c. Effective law g = law(g_b + (1-k) q_c).
Weight on the charge: w = (1-k) g. MW-like: M_b = 6e10 Msun (Hernquist a = 1.7 kpc for simplicity),
inherited charge halo NFW M200 = 1e12, c = 10 (field q_c = G M_c(<r)/r^2).
Also: required (1-k) for sigma^2/V^2 = 0.1 in a rho ~ r^-2 halo is 0.2."""
import numpy as np
from scipy.optimize import brentq
G = 4.30091e-6  # kpc (km/s)^2 / Msun
a0 = 1.132e-10 * 3.0857e19 / 1e6  # (km/s)^2 / kpc
def Vp(p): return 2.0*p*((1.0-p)**-0.5-1.0)
def law(gN):  # returns g (units a0) for g_N (units a0): g = gN + q, V'(q)=gN
    q = brentq(lambda q: Vp(q)-gN, 0, 1-1e-15, xtol=1e-15)
    return gN + q
Mb, ab = 6e10, 1.7
M200, c = 1e12, 10.0
rho_crit = 136.0  # Msun/kpc^3 (h=0.7)
R200 = (3*M200/(4*np.pi*200*rho_crit))**(1/3); rs = R200/c
mu = lambda x: np.log(1+x) - x/(1+x)
def Mc(r): return M200*mu(r/rs)/mu(c)
print(f"R200 = {R200:.0f} kpc, rs = {rs:.1f} kpc, a0 = {a0:.3f} (km/s)^2/kpc")
for k in [1.0, 0.99, 0.97, 0.9, 0.8]:
    out=[]
    for r in [5, 10, 30, 100, 300]:
        gb = G*Mb/(r+ab)**2/a0
        qc = G*Mc(r)/r**2/a0
        g0 = law(gb); g1 = law(gb + (1-k)*qc)
        out.append(f"{r}:{g1/g0-1:+.3f}")
    print(f"k={k}: weight/g = {1-k:.2f}, sigma^2/V^2 (r^-2 halo) = {(1-k)/2:.3f}; g/g_law-1 at r[kpc] -> "+" ".join(out))
# what (1-k) keeps |dg/g| < 0.03 at all r<=300 kpc
for tol in [0.01, 0.03]:
    f = lambda e: max(law(G*Mb/(r+ab)**2/a0 + e*G*Mc(r)/r**2/a0)/law(G*Mb/(r+ab)**2/a0)-1 for r in np.linspace(2,300,300)) - tol
    e = brentq(f, 1e-6, 1.0)
    print(f"RAR tol {tol}: 1-k <= {e:.4f}  -> sigma^2/V^2 <= {e/2:.4f}")
