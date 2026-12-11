"""1122 / E -- energy budget of a collisionless, fully supported charge; law distortion at the bar's corotation."""
import numpy as np
from scipy.optimize import brentq
a0 = 1.132e-10 * 3.0857e19 / 1e6; G = 4.30091e-6; sst = 248.0
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
def Vp(p): return 2 * p * ((1 - p / a0) ** -0.5 - 1)
def Vpp(p): x = p / a0; return 2 * ((1 - x) ** -0.5 - 1) + x * (1 - x) ** -1.5
tau = lambda e, V: 2 * (2 * e / 3) / V**2          # isotropic: sigma^2 = 2e/3 (e = kinetic energy per unit mass)

P("Q1 -- energy per unit charge mass and implied tau = 2 sigma^2/V^2 (sigma^2 = 2e/3), if nothing is removed")
for name, V in (("Milky Way", 210.0), ("dwarf", 50.0)):
    Vpol = 25.0
    frac_late = 1 - (Vpol / V) ** 3          # mass accreted after polarisation (M ~ V^3 scaling), indicative
    terms = {"(a) inherited at polarisation (1/2 Vpol^2)": 0.5 * Vpol**2,
             "(b) infall through the wall (~0.7 V^2)": 0.7 * V**2,
             "(c) latent heat sigma*^2": sst**2,
             "(d1) bar heating 534 (km/s)^2/Gyr x 10 Gyr (inner MW)": 5340.0 if V > 100 else 0.0,
             "(d2) accretion heating 430 (km/s)^2/Gyr x 10 Gyr (outer)": 4300.0 if V > 100 else 750.0}
    P(f"  {name}: V={V}, fraction of charge accreted after polarisation ~ {frac_late:.4f}")
    for k, e in terms.items():
        P(f"    {k:58s} e={e:9.0f} (km/s)^2  tau={tau(e, V):7.3f}")
    P(f"    allowed outside: tau < 0.03  ->  e < {0.03*V**2*3/4:.0f} (km/s)^2 ; sigma < {np.sqrt(0.015)*V:.0f} km/s")

P("\nQ3 -- law distortion at the Milky Way bar corotation (6.6 kpc) with full support")
Vt, Vb, R = 230.5, 189.0, 6.6
gb = Vb**2 / R; q = (Vt**2 - Vb**2) / R
P(f"  g_b/a0={gb/a0:.2f}, q/a0={q/a0:.3f} (law check: V'(q)/g_b={Vp(q)/gb:.2f}), stiffness V''(q)={Vpp(q):.2f}")
for sig in (60.0, 100.0, 161.0):
    for slope in (2.0, 2.5):
        acc = sig**2 * slope / R              # |grad P|/rho for isothermal-like profile
        dq = acc / Vpp(q)
        q2 = max(q - dq, 0)
        P(f"  sigma={sig:5.0f} (sigma/V={sig/Vt:.2f}), dln rho/dln r=-{slope}: dq/a0={dq/a0:.3f}, "
          f"dlog g = {np.log10((gb+q2)/(gb+q)):+.3f}  (dlog V = {0.5*np.log10((gb+q2)/(gb+q)):+.3f})")
open("/home/claude/gkr/dossier_1122/E/out_e1122.txt", "w").write("\n".join(out) + "\n")
