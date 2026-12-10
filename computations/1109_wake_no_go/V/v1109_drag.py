"""Dossier 1109 - verifier V. Drag (generalised Coulomb log) for
 (a) an isotropic oscillator medium of frequency w0 (A1 check),
 (b) the R-term of A3, full R (with transverse part) and R_L only, as a function of eta.
Point mass, velocity V along x, charge polarisation p along z (circular orbit, V perp p).
L = (1/4pi) Int dOmega c(n)^2/|n_V| * Theta(kmin < w(n)/(|n_V| V) < kmax)
(F = 4 pi G^2 M^2 rho / V^2 * L ; L -> ln(kmax/kmin) for a dust medium).
c(n): coupling of the charge to the perturber (=1 in v26), w(n)^2 = G0*K(n).
"""
import numpy as np

r, V, bmin = 50.0, 182.0, 3.0
npar, nperp = 0.392, 0.183
Om = V/r
G0 = (0.407*Om)**2/nperp
kmin, kmax = 1/r, 1/bmin

nth, nph = 1601, 1600
ct = np.linspace(-1, 1, nth)                 # cos(theta) from z = p
ph = (np.arange(nph)+0.5)*2*np.pi/nph
CT, PH = np.meshgrid(ct, ph, indexing='ij')
ST = np.sqrt(1-CT**2)
nV = np.abs(ST*np.cos(PH)) + 1e-300
mu = CT
dA = (ct[1]-ct[0])*(2*np.pi/nph)
nu = npar*mu**2 + nperp*(1-mu**2)
mT = (npar-nperp)*mu*np.sqrt(1-mu**2)

def L_of(K, c):
    w = np.sqrt(G0*K)
    ks = w/(nV*V)
    th = (ks > kmin) & (ks < kmax)
    return np.sum(np.where(th, c**2/nV, 0))*dA/(4*np.pi)

print(f"r={r} V={V} b_min={bmin}: ln(kmax/kmin)={np.log(kmax/kmin):.3f}")
print("(a) isotropic w0: L vs w0 b_min/V  [Bohr: ln(V/(w0 b_min)) for V/r < w0 < V/b_min]")
for x in [0.01, 0.1, 0.3, 0.5, 0.9, 1.0, 1.5]:
    w0 = x*V/bmin
    K = np.full_like(nu, w0**2/G0)
    print(f"   w0 b/V={x:4.2f}  w0/Om={w0/Om:6.2f}  L={L_of(K, np.ones_like(nu)):.3f}"
          f"  Bohr={max(0, np.log(min(r, V/w0)/bmin)):.3f}")

print("(b) R-term:   eta, L_fullR, L_RL-only (normalised to v26), static law error for mu=0.5 (full R)")
L0 = L_of(nu, np.ones_like(nu))
for eta in [0, 1, 10, 1e2, 1e3, 1e4, 1e6]:
    c = (1+eta*(1+nu))/(1+eta)
    Kfull = nu*(1+eta*(1+nu))/(1+eta) + eta*mT**2
    KL = nu*(1+eta*(1+nu))/(1+eta)
    Lf, LL = L_of(Kfull, c), L_of(KL, c)
    m5 = 0.5; nu5 = npar*m5**2+nperp*(1-m5**2); mT5 = (npar-nperp)*m5*np.sqrt(1-m5**2)
    c5 = (1+eta*(1+nu5))/(1+eta); K5 = nu5*(1+eta*(1+nu5))/(1+eta)+eta*mT5**2
    print(f"   eta={eta:8g}: L_full/L26={Lf/L0:.3f}  L_RL/L26={LL/L0:.3f}  "
          f"static response mu=0.5: chi*nu={c5/K5*nu5:.3f}   G_fast/G={1/(1+eta):.1e}")
print(f"   L26 = {L0:.3f}")
