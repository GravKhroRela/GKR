"""Autres - is the law state itself polarisable? Return condition inside massive galaxies.
Law state: charge carries the phantom field q = psi(g), rho_c = div(q)/4piG.
return (spontaneous) if  sig*^2 rho_c < Pi0(z)/4 + V(q)/4piG ; coexistence lost if sig*^2 rho_c < Pi0/2 + U1(q)/4piG.
Baryons: point mass, and Hernquist sphere (a = 0.55 R_e) as a rough extended model.
Also: RC100-like galaxies at z = 0.6-2.5 (check at R_e).
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from lib1229 import *

def law_profile(Mb, a, r):
    """Hernquist baryons (a=0 -> point mass): returns q(r), rho_c(r) of the law state"""
    Mbar = lambda rr: Mb * rr**2 / (rr + a)**2
    gb = G * Mbar(r) / r**2
    q = q_law_v(gb)
    Mc = q * r**2 / G
    dMc = np.gradient(Mc, r)
    rho = dMc / (4 * np.pi * r**2)
    return q, rho, gb

def report(Mb, a, z=0.0, label=""):
    Vf = (G * Mb * A0)**0.25
    rM = np.sqrt(G * Mb / A0)
    r = np.logspace(np.log10(0.3), np.log10(3000), 6000)
    q, rho, gb = law_profile(Mb, a, r)
    ret = SIGS**2 * rho < Pi0(z) / 4 + V(q) / FOURPIG
    coex = SIGS**2 * rho > Pi0(z) / 2 + U1(q) / FOURPIG
    birth = SIGS**2 * rho > Pi0(z) + (U1(q) + q**2 / 2) / FOURPIG
    def rng(mask):
        if not mask.any(): return "none"
        idx = np.where(mask)[0]
        # contiguous segments
        segs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
        return ", ".join(f"{r[s[0]]:.1f}-{r[s[-1]]:.1f}" for s in segs)
    print(f"{label} Mb={Mb:.2e} a={a:.1f} z={z}: Vf={Vf:5.1f} rM={rM:6.1f} kpc | return in [{rng(ret)}] kpc |"
          f" not preferred (no coexistence) in [{rng(~coex)}] | no birth in [{rng(~birth)}]")

print("Point masses (z = 0):")
for Vf in [150, 200, 250, 300, 350, 400, 450, 500, 570]:
    Mb = Vf**4 / (G * A0)
    report(Mb, 0.0, 0.0, "  PM")
print("\nHernquist spheres (a = 0.55 Re, Re from a rough size-mass relation Re = 4 (Mb/1e11)^0.3 kpc):")
for Vf in [250, 300, 350, 400, 450, 500, 570]:
    Mb = Vf**4 / (G * A0)
    Re = 4.0 * (Mb / 1e11)**0.3
    report(Mb, 0.55 * Re, 0.0, f"  H(Re={Re:4.1f})")
print("\nAnalytic asymptotes (point mass), x = r/r_M:")
print("  deep (x>>1): return iff x < (Vf/sig*)^2/3 ; strong field (x<<1): return iff x > 1.2 (sig*/Vf)^2 ; r > 1.2 sig*^2/a0 =",
      1.2 * SIGS**2 / A0, "kpc")
# minimal Vf for which a returning shell exists (point mass)
from scipy.optimize import brentq
def has_ret(Vf, a_over_rM=0.0):
    Mb = Vf**4 / (G * A0); rM = np.sqrt(G * Mb / A0)
    r = np.logspace(np.log10(0.01 * rM), np.log10(100 * rM), 6000)
    q, rho, gb = law_profile(Mb, a_over_rM * rM, r)
    return np.max(V(q) / FOURPIG + Pi0() / 4 - SIGS**2 * rho)
for aa in [0.0, 0.1, 0.3]:
    Vc = brentq(lambda v: has_ret(v, aa), 150, 900, xtol=0.1)
    print(f"  minimal Vf with a returning shell (Hernquist a = {aa} r_M): {Vc:.0f} km/s = {Vc/SIGS:.3f} sig*")

print("\nRC100-like galaxies at their redshift (law state at R_e):")
for z, Mb, Re in [(0.6, 3e10, 4.0), (1.0, 1e11, 5.0), (1.5, 1e11, 4.0), (2.0, 2e11, 4.0), (2.5, 2e11, 3.0)]:
    a = 0.55 * Re
    r = np.array([Re * 0.999, Re, Re * 1.001])
    rr = np.logspace(-1, 3, 4000)
    q, rho, gb = law_profile(Mb, a, rr)
    i = np.argmin(abs(rr - Re))
    gain = SIGS**2 * rho[i]
    print(f"  z={z} Mb={Mb:.0e} Re={Re}: q/a0={q[i]/A0:.2f}  gain/[Pi0(z)/4+V/4piG]={gain/(Pi0(z)/4+V(q[i])/FOURPIG):7.1f}"
          f"  gain/[Pi0(z)/2+U1/4piG]={gain/(Pi0(z)/2+U1(q[i])/FOURPIG):6.2f}  gain/[Pi0(z)+(U1+q^2/2)/4piG]={gain/(Pi0(z)+(U1(q[i])+q[i]**2/2)/FOURPIG):5.2f}")
