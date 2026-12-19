"""Q1 - one pairing or two?  Structural checks.

(a) layer gap function G(y) = int_0^{1/3} N(xi)(xi - sqrt(xi^2+y^2)) dxi, N = 3 xi  (v27 eq. gapdirac)
(b) the 'number equation' of the layer channel, n_lay(y) = int N (1 - xi/E): local, ~ (3/2) y^2 ln(1/3y)
(c) four-state realisation: the azimuth generator of the layer pseudo-spin does not commute with H at y != 0
(d) Gauss non-locality: at equal local field q, the charge density of the law differs between galaxies
(e) a0 universal vs charge density varying: the law's rotors cannot be the charge's own trios
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib1241 import *

out = []
P = out.append

# (a)
def Gt_closed(y):
    return y**3 - ((1 + 9 * y**2) ** 1.5 - 1) / 27

def Gt_int(y):
    return quad(lambda x: 3 * x * (x - np.sqrt(x * x + y * y)), 0, 1 / 3, epsabs=1e-14)[0]

P("(a) layer gap function, closed form vs integral")
for y in [1e-3, 1e-2, 0.1, 0.5, 2.0]:
    P(f"   y={y:7.3g}  closed={Gt_closed(y): .12e}  integral={Gt_int(y): .12e}")
P(f"   int_0^1/3 N(xi)/xi dxi = {quad(lambda x: 3.0, 0, 1/3)[0]:.12f}  (critical coupling at lambda = 1)")

# (b)
def n_lay(y):
    return quad(lambda x: 3 * x * (1 - x / np.sqrt(x * x + y * y)), 0, 1 / 3, epsabs=1e-15, limit=200)[0]

P("\n(b) layer-channel 'number' n_lay(y) = int N (1 - xi/E) dxi  vs  (3/2) y^2 ln(1/(3y))")
for y in [1e-4, 1e-3, 1e-2, 0.05]:
    a = 1.5 * y * y * np.log(1 / (3 * y))
    P(f"   y={y:7.1e}  n_lay={n_lay(y):.6e}  (3/2)y^2 ln(1/3y)={a:.6e}  ratio={n_lay(y)/a:.4f}  (n_lay - asym)/y^2={(n_lay(y)-a)/y**2:.4f}")
P("   -> a local function of the field y: it cannot be the charge density, which Gauss's law ties to the divergence of P_c")

# (c)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
I2 = np.eye(2)
Gam = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s3, I2), np.kron(s2, I2)]
for i in range(5):
    for j in range(5):
        ac = Gam[i] @ Gam[j] + Gam[j] @ Gam[i]
        assert np.allclose(ac, 2 * (i == j) * np.eye(4))
G4 = Gam[3]  # Gamma_4 : the 'layer' direction
P("\n(c) four-state rotor H = (y^2+2D^2)/2 + D (y Gamma_1 + D Gamma_4); azimuth generator of the layer pseudo-spin = Gamma_4/2")
D = 0.2
for y in [0.0, 1e-3, 0.05, 0.3]:
    H = 0.5 * (y * y + 2 * D * D) * np.eye(4) + D * (y * Gam[0] + D * G4)
    comm = H @ G4 - G4 @ H
    e0 = np.linalg.eigvalsh(H)[0]
    P(f"   y={y:6.3g}  ||[H, Gamma_4]|| = {np.linalg.norm(comm, 2):.6f}  (expected 2 D y = {2*D*y:.6f})   E0={e0:.10f}  exact={(np.sqrt(D*D+y*y)-D)**2/2:.10f}")
P("   -> the source y acts as a real external pair field: it breaks the pseudo-spin U(1) explicitly; no conserved pair number")

# (d)
def g_law(gN):
    x = gN / A0   # work in units of a0 (brentq tolerances are absolute)
    f = lambda g: (g - x) * (2 * g - x) ** 2 - x * (4 * g - 3 * x)
    return A0 * brentq(f, x * (1 + 1e-14), x + 2 * np.sqrt(x) + 2, xtol=1e-15, rtol=1e-14)

def profile(Mb, r):
    gN = G * Mb / r**2
    q = np.array([g_law(x) - x for x in gN])
    rq = r**2 * q
    rho = np.gradient(rq, r) / (4 * np.pi * G * r**2)
    return q, rho

P("\n(d) point masses with the law: charge density at equal local support field q")
r = np.geomspace(0.05 * KPC, 2000 * KPC, 6000)
res = {}
for Mb in [1e9, 1e11]:
    q, rho = profile(Mb * MSUN, r)
    res[Mb] = (q, rho)
for qa in [0.3, 0.1, 0.03]:
    qt = qa * A0
    vals = []
    for Mb in [1e9, 1e11]:
        q, rho = res[Mb]
        i = np.argmin(abs(q - qt))
        vals.append((r[i] / KPC, rho[i]))
    P(f"   q = {qa:4.2f} a0 : M=1e9 at r={vals[0][0]:7.2f} kpc rho={vals[0][1]:.3e} ; M=1e11 at r={vals[1][0]:7.2f} kpc rho={vals[1][1]:.3e} ; ratio={vals[0][1]/vals[1][1]:.2f}  (deep limit sqrt(M2/M1) = 10)")
P("   -> same local field, densities differ by ~sqrt(M2/M1): no local 'number equation' rho = f(y) exists")

# (e)
P("\n(e) energy density of the law's rotors vs rest-energy density of the charge")
P(f"   eps_L = B^2/4piG = {EPS_L:.3e} J/m^3")
for name, rho, sig in SITES:
    P(f"   {name:38s} rho={rho:.3e} kg/m^3  rho c^2/eps_L = {rho*C**2/EPS_L:.3e}   a0 if B^2 = 4piG rho c^2 x const would scale as sqrt(rho): {np.sqrt(rho/SITES[1][1]):.3g} x (r_ex value)")
P("   -> a0 is universal while the charge density spans ~6 decades: the rotors of the law must be a vacuum population")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
