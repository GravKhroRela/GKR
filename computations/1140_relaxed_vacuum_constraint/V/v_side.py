"""Side effects: satellite friction, external-field decoupling (dossier 1140, V)."""
import numpy as np
from scipy.optimize import brentq
Vp = lambda q: 2*q*((1-q)**-0.5 - 1)
Vpp = lambda q: 2*((1-q)**-0.5 - 1) + q*(1-q)**-1.5
q_of_g = lambda g: brentq(lambda q: q + Vp(q) - g, 1e-12, 1-1e-14)
a0 = 3493.0  # (km/s)^2/kpc

def lnL_eff(r, b, L):
    F = lambda x: 0.5*(np.log(1+x*x) + 1/(1+x*x))
    return F(L/b) - F(L/r)

print("Satellite friction from the host charge: ln Lambda_eff / ln(r/b)  (cold medium, eps^2 weighting)")
print(" r(kpc) V   g/a0   nu_par nu_perp | ell_v  L(kpc)  | b=0.5   b=1    b=3    b=8 (kpc)")
for r in [20, 50, 100, 200]:
    V = 200.0 if r < 150 else 180.0
    g = V**2/r/a0; q = q_of_g(g); nu = np.sqrt(Vpp(q)*Vp(q)/q)  # geometric mean of branches
    for ell in [0.5, 1.0, 2.0, 5.0, 20.0]:
        L = ell/np.sqrt(nu)
        fr = [max(lnL_eff(r, b, L), 0)/np.log(r/b) for b in [0.5, 1, 3, 8]]
        print("%5d %5.0f %6.3f %6.3f %6.3f | %5.1f %6.2f | %s" % (r, V, g, Vpp(q), Vp(q)/q, ell, L, "  ".join("%5.3f" % f for f in fr)))
    print()

print("Charge-star decoupling in a uniform external field g_e (linear estimate d/r ~ (g_e/g)(r/ell)^2):")
cases = [("MW in Local Group (M31)", 3.0e-3), ("satellite domain in MW at 100 kpc", 0.1), ("Coma UDG member", 0.5)]
for name, ge in cases:
    print(" ", name, " g_e/a0 =", ge)
    for r, V in [(5, 220), (10, 220), (30, 200), (100, 190), (300, 180)] if "MW" in name else [(1, 30), (3, 30), (10, 30)]:
        g = V**2/r/a0
        row = []
        for ell in [0.5, 1, 3, 10, 30, 100]:
            row.append((ge/g)*(r/ell)**2)
        print("    r=%5.0f kpc g/a0=%.3f : d/r = %s  (ell_v = 0.5,1,3,10,30,100 kpc)" % (r, g, "  ".join("%.2g" % x for x in row)))
# minimal ell_v such that d/r < 0.1 everywhere out to r_max
print("\nMinimal ell_v for d/r < 0.1 (external-field decoupling negligible):")
for name, ge, rmax, V in [("MW, M31 field, r<=300 kpc", 3e-3, 300, 180), ("MW, M31 field, r<=50 kpc", 3e-3, 50, 200),
                          ("Coma UDG, r<=10 kpc", 0.5, 10, 30), ("dwarf domain in host field 0.1 a0, r<=20 kpc", 0.1, 20, 40)]:
    g = V**2/rmax/a0
    print("  %-45s ell_v > %.0f kpc" % (name, rmax*np.sqrt(ge/g/0.1)))
# acoustic speed of the charge with soft vacuum
G = 4.30e-6
for rho in [1e6, 1e7, 1e8]:
    w = np.sqrt(4*np.pi*G*rho)
    print("rho_c = %.0e Msun/kpc^3: sqrt(4 pi G rho) = %.1f km/s/kpc -> c_v = %.1f km/s per kpc of ell_v" % (rho, w, w))
