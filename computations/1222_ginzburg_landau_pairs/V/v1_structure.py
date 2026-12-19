"""Dossier 1222 - verifier V. Structural checks (numerical verification of hand derivations).

(a) CP1 / Anderson pseudospin reading of lam = sin^2(pi u/2):
    z = (cos(chi), sin(chi) e^{i phi}), chi = pi u / 2, lam = |z2|^2,
    Fubini-Study |dz|^2 - |z^dag dz|^2 = chi'^2 + lam(1-lam) phi'^2 = |dn|^2/4, n = z^dag sigma z.
    So K_u u'^2/2 = (2K_u/pi^2) chi'^2 = (K_u/2pi^2)|dn|^2 at frozen azimuth.
(b) GKR selection thresholds at q = 0 (penalty-driven) and at Pi = 0 (field-driven, linear U1).
(c) BCS at T = 0 with a Zeeman field (Pauli limit): supercooling, Clogston, superheating fields.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

out = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ---------------- (a) CP1 identity, random smooth profiles ----------------
rng = np.random.default_rng(1)
x = np.linspace(0, 1, 20001); h = x[1] - x[0]
u = 0.5 * (1 + np.tanh((x - 0.5) / 0.08)) + 0.02 * np.sin(7 * x)
phi = 3.0 * np.sin(2.3 * x) + 0.4 * x**2
chi = np.pi * u / 2
z1 = np.cos(chi) + 0j; z2 = np.sin(chi) * np.exp(1j * phi)
dz1 = np.gradient(z1, h); dz2 = np.gradient(z2, h)
FS = (np.abs(dz1)**2 + np.abs(dz2)**2) - np.abs(np.conj(z1) * dz1 + np.conj(z2) * dz2)**2
lam = np.abs(z2)**2
pred = np.gradient(chi, h)**2 + lam * (1 - lam) * np.gradient(phi, h)**2
nx = 2 * np.real(np.conj(z1) * z2); ny = 2 * np.imag(np.conj(z1) * z2); nz = np.abs(z1)**2 - np.abs(z2)**2
dn2 = np.gradient(nx, h)**2 + np.gradient(ny, h)**2 + np.gradient(nz, h)**2
sl = slice(50, -50)
p("(a) CP1: max|lam - sin^2(pi u/2)| =", f"{np.max(np.abs(lam - np.sin(np.pi*u/2)**2)):.1e}")
p("    max|FS - [chi'^2 + lam(1-lam)phi'^2]| / max FS =", f"{np.max(np.abs(FS - pred)[sl]) / np.max(FS[sl]):.1e}")
p("    max|FS - |dn|^2/4| / max FS =", f"{np.max(np.abs(FS - dn2 / 4)[sl]) / np.max(FS[sl]):.1e}")
p("    lam = (1 - n_z)/2 :", f"{np.max(np.abs(lam - (1 - nz) / 2)):.1e}",
  "; pair amplitude |z1 z2| = sqrt(lam(1-lam)) = sin(pi u)/2 :",
  f"{np.max(np.abs(np.abs(z1 * z2) - np.abs(np.sin(np.pi * u)) / 2)):.1e}")
p("    phase stiffness factor lam(1-lam): 0 at lam=0 and lam=1, max 1/4 at lam=1/2 (wall centre)")

# ---------------- (b) GKR thresholds ----------------
# E(lam) = Pi0 lam/(1+lam) - g lam   (q = 0);  stability of u=0 : E'(0) < 0 -> birth ; u=1 metastable iff E'(1) < 0
Pi = lambda l, P0: P0 * l / (1 + l)
g = 1.0
P_birth = brentq(lambda P0: (Pi(1e-9, P0) - Pi(0, P0)) / 1e-9 - g, 1e-6, 100)
P_coex = brentq(lambda P0: Pi(1, P0) - g, 1e-6, 100)
P_ret = brentq(lambda P0: (Pi(1, P0) - Pi(1 - 1e-9, P0)) / 1e-9 - g, 1e-6, 100)
p("(b) GKR, q = 0, fixed latent gain g = sigma*^2 rho: Pi0 at birth : coexistence : return =",
  f"{P_birth:.4f} : {P_coex:.4f} : {P_ret:.4f}")
# field-driven, Pi = 0, U1 = q^2/2 (+V): E = lam(U1+q^2/2)/4piG - lam^2 q^2/8piG - g lam ; in units B = q^2/8piG
#   E(lam) = B(2 lam - lam^2) - g lam  (V neglected)
Bb = brentq(lambda B: 2 * B - g, 1e-9, 10)          # E'(0)=0
Bc = brentq(lambda B: B - g, 1e-9, 10)              # E(1)=0
p("    GKR, Pi = 0, linear support: field energy q^2/8piG at birth : coexistence =", f"{Bb:.4f} : {Bc:.4f}",
  "-> q_birth/q_coex =", f"{np.sqrt(Bb / Bc):.6f}", "(1/sqrt2 =", f"{1/np.sqrt(2):.6f})")
p("    field-driven return needs E'(1) = [U1 - q^2/2]/4piG - g = V(q)/4piG - g = 0: only at the nonlinear scale (V ~ q^3/3a0)")

# ---------------- (c) BCS T = 0 with Zeeman h (weak coupling, units N0 = 1, Delta0 = 1) ----------------
wD = 200.0
Vc = 1.0 / np.arcsinh(wD / 1.0)                    # gap equation 1 = V * asinh(wD/Delta0) -> Delta0 = 1
def Omega(D, hz):
    """Omega_S(D,h) - Omega_N(h) per N0, T = 0: D^2/V + int_{-wD}^{wD} dxi [|xi| - E + min(0, E - h)] - (-h^2)."""
    if D == 0:
        return 0.0
    f = lambda xi: (abs(xi) - np.sqrt(xi**2 + D**2)) + min(0.0, np.sqrt(xi**2 + D**2) - hz)
    pts = [np.sqrt(max(hz**2 - D**2, 0.0))] if hz > D else None
    val = 2 * quad(f, 0, wD, points=pts, limit=400)[0]
    return D**2 / Vc + val + hz**2
Ds = np.linspace(1e-3, 1.3, 1300)
def branch_min(hz):
    vals = np.array([Omega(D, hz) for D in Ds]); i = np.argmin(vals); return Ds[i], vals[i]
# Clogston: Omega(Delta0, h) = 0
hP = brentq(lambda hz: Omega(1.0, hz), 0.5, 0.9)
# supercooling: curvature of Omega at D -> 0 changes sign
def curv0(hz, d=1e-3):
    return Omega(d, hz) / d**2
hsc = brentq(curv0, 0.3, 0.7)
# superheating: the gapped branch (D > h) stationary point disappears at h = Delta0 (D = 1 for all h < 1 at T=0)
def dOm(D, hz, e=1e-4): return (Omega(D + e, hz) - Omega(D - e, hz)) / (2 * e)
p("(c) BCS, T = 0, Zeeman h (Delta0 = 1): supercooling h_sc =", f"{hsc:.4f}", "; Clogston h_P =", f"{hP:.4f}",
  "; gapped branch dOmega/dD at D = 1, h = 0.95:", f"{dOm(1.0, 0.95):.1e}", "(stationary up to h = Delta0 = 1)")
p("    in h^2: supercooling : Clogston : superheating =", f"{hsc**2:.4f} : {hP**2:.4f} : 1.0000",
  "-> ratios", f"1 : {hP**2 / hsc**2:.3f} : {1 / hsc**2:.3f}")
p("    GKR (q = 0, in Pi0):  1 : 2 : 4 ; GKR (Pi = 0, in q^2): 1 : 2 : (nonlinear)")

open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
