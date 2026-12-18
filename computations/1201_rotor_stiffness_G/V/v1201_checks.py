#!/usr/bin/env python3
"""V 1201 - independent checks for g^2/4pi = G m^2/(hbar c) and u_pol''(0) = 4 pi G.

A. Scales: d in Planck lengths vs kappa (order n=2), kappa needed for given d,
   M/t, g^2, epsilon_Lambda, saturation flux E_*.
B. Real-valued link flux with Gauss law on a periodic cubic lattice:
   static energy of a +1/-1 pair -> Coulomb with alpha_eff = g^2/4pi.
C. Integer link flux, electric term only: exact minimum by MILP -> linear in
   the L1 distance (confining string), not Coulomb.
D. Order n: J = kappa t (M/t)^n -> G_eff(M); only n = 2 is M independent.
E. Rotor representation: series of U1(p) = 2B^2 (y d + G2L(y)) - p^2/2 with
   G2L = -y^2/2 + y^3 + ..., d = p/B, y = d/sqrt(1-6d), B = 6 a0.
"""
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

# ---------------------------------------------------------------- constants
hbar = 1.054571817e-34
c = 2.99792458e8
G = 6.67430e-11
eV = 1.602176634e-19
hbarc_eVm = 1.97327e-7            # 197.327 MeV fm
lP = 1.616e-35
EP_eV = 1.221e28
a0 = 1.2e-10

print("=== A. Scales ===")
print(f"check lP from hbar,G,c: {np.sqrt(hbar*G/c**3):.4e} m (given 1.616e-35)")
for kappa in [1.0, 1/6, 1e-2]:
    d = np.sqrt(np.pi/kappa)*lP
    print(f"kappa={kappa:8.3g}: d = sqrt(pi/kappa) lP = {np.sqrt(np.pi/kappa):.3f} lP = {d:.3e} m,"
          f" t = hbar c/2d = {hbarc_eVm/(2*d)/1e9:.3e} GeV")
for m_eV in [6e-3, 12e-3, 1.0, 2.0]:
    alphaG = (m_eV/EP_eV)**2
    lam = hbarc_eVm/m_eV
    print(f"m={m_eV:7.3g} eV: Gm^2/hbar c = {alphaG:.3e}, g^2 = {4*np.pi*alphaG:.3e},"
          f" Compton length = {lam:.3e} m, kappa if d=Compton: {np.pi*(lP/lam)**2:.3e}")
for d in [84e-6, 71e-6, 1e-6, 1e-15]:
    kap = np.pi*(lP/d)**2
    t_eV = hbarc_eVm/(2*d)
    print(f"d={d:.2e} m: kappa needed = pi (lP/d)^2 = {kap:.3e}; t = {t_eV:.3e} eV;"
          f" M/t for M=6,12 meV: {6e-3/t_eV:.3g}, {12e-3/t_eV:.3g}; for 1,2 eV: {1/t_eV:.3g}, {2/t_eV:.3g}")
# Planckian lattice: M/t
d = np.sqrt(np.pi)*lP
t_eV = hbarc_eVm/(2*d)
print(f"Planckian lattice kappa=1: M/t (M=6 meV) = {6e-3/t_eV:.3e}; g^2 = kappa (M/t)^2 = {(6e-3/t_eV)**2:.3e}"
      f" vs 4pi (M/EP)^2 = {4*np.pi*(6e-3/EP_eV)**2:.3e}")

# epsilon_Lambda = B^2/(4 pi G), B = 6 a0
B = 6*a0
epsL = B**2/(4*np.pi*G)
H0 = 67.4e3/3.0857e22
rho_crit_c2 = 3*H0**2/(8*np.pi*G)*c**2
print(f"epsilon_Lambda = B^2/4piG = {epsL:.3e} J/m^3 ; rho_Lambda c^2 (Omega_L=0.685, h=0.674) = {0.685*rho_crit_c2:.3e} J/m^3")
d_rot = (hbar*c/(2*epsL))**0.25
print(f"lattice with t/d^3 = epsilon_Lambda (t = hbar c/2d): d = {d_rot:.3e} m")
for d in [84e-6, d_rot]:
    for m_eV in [6e-3, 12e-3, 1.0]:
        m = m_eV*eV/c**2
        Estar = B*d**2/(4*np.pi*G*m)
        print(f"  d={d:.2e} m, m={m_eV:g} eV: saturation flux E_* = B d^2/(4 pi G m) = {Estar:.3e} quanta;"
              f" 1/g = {1/np.sqrt(4*np.pi)/(m_eV/EP_eV):.3e}")

print("\n=== B. Real flux + Gauss, periodic L^3 lattice (d=1, J=1) ===")
L = 48
k = 2*np.pi*np.fft.fftfreq(L)
KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
lap = 4*(np.sin(KX/2)**2 + np.sin(KY/2)**2 + np.sin(KZ/2)**2)   # eigenvalues of -Delta_lat


def static_energy(rho, J=1.0):
    """min sum_links J E^2 s.t. div E = rho (real E). E = -grad phi, -Lap phi = rho."""
    rk = np.fft.fftn(rho)
    with np.errstate(divide="ignore", invalid="ignore"):
        phik = np.where(lap > 0, rk/lap, 0.0)
    phi = np.real(np.fft.ifftn(phik))
    # forward differences E_a(x) = phi(x) - phi(x+e_a)
    E2 = sum(np.sum((phi - np.roll(phi, -1, axis=a))**2) for a in range(3))
    # check Gauss: div E = sum_a E_a(x) - E_a(x-e_a)
    div = sum((phi - np.roll(phi, -1, axis=a)) - np.roll(phi - np.roll(phi, -1, axis=a), 1, axis=a) for a in range(3))
    return J*E2, np.max(np.abs(div - rho))


Eself = None
rows = []
for r in [1, 2, 4, 6, 8, 12]:
    rho = np.zeros((L, L, L))
    rho[0, 0, 0] = 1.0
    rho[r, 0, 0] = -1.0
    Etot, gerr = static_energy(rho)
    rows.append((r, Etot, gerr))
# infinite-separation reference: 2 * self energy = 2 * J * G_lat(0), G_lat(0)=0.2527 (Watson) for -Delta
G0 = 0.252731
print(" r   E_pair    2J[G(0)-G(r)] model   -> V(r)=E-2J G(0)   compare -2J/(4 pi r)   Gauss err")
for r, Etot, gerr in rows:
    V = Etot - 2*G0
    print(f"{r:3d} {Etot:9.5f}   {V:+.5f}   {-2/(4*np.pi*r):+.5f}   ratio {V/(-2/(4*np.pi*r)):.3f}   {gerr:.1e}")
print("Interpretation: V(r) -> -(2J d)/(4 pi r) (opposite charges). With J = hbar c g^2/(2d):"
      " |V| = (g^2/4pi) hbar c / r, i.e. alpha_eff = g^2/4pi.  Finite-L periodic offsets explain ratio != 1 at large r.")

# Parseval: cost of a smooth density = sum_k (J d / m^2)... in lattice units energy = J sum |rho_k|^2/lap_k / N
rng = np.random.default_rng(1)
rho = rng.normal(size=(L, L, L))
rho -= rho.mean()
Etot, _ = static_energy(rho)
rk = np.fft.fftn(rho)
pars = np.sum(np.where(lap > 0, np.abs(rk)**2/np.where(lap > 0, lap, 1), 0))/L**3
print(f"Parseval check: flux energy {Etot:.6f} vs sum |rho_k|^2/k_lat^2 /N = {pars:.6f}")
print("=> with J = 2 pi G m^2/d and rho_mass = m rho/d^3: energy = 2 pi G sum |rho_mass,k|^2/k^2 -> K = 4 pi G/k^2")

print("\n=== C. Integer flux, electric term only: exact MILP minimum ===")
Ls = 7                      # open cubic lattice Ls^3
idx = lambda x, y, z: (x*Ls + y)*Ls + z
links = []
for x in range(Ls):
    for y in range(Ls):
        for z in range(Ls):
            for a, (dx, dy, dz) in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1)]):
                X, Y, Z = x+dx, y+dy, z+dz
                if X < Ls and Y < Ls and Z < Ls:
                    links.append((idx(x, y, z), idx(X, Y, Z)))
nL, nS = len(links), Ls**3
Kmax = 3   # unit increments per sign; E in [-Kmax, Kmax]; cost increments 1,3,5 (E^2 convex)
# variables: for each link, Kmax positive units p_k and Kmax negative units n_k
nv = 2*Kmax*nL
cost = np.zeros(nv)
for l in range(nL):
    for kk in range(Kmax):
        cost[(2*l)*Kmax + kk] = 2*kk + 1
        cost[(2*l+1)*Kmax + kk] = 2*kk + 1


def int_min(src, snk):
    A = lil_matrix((nS, nv))
    for l, (i, j) in enumerate(links):
        for kk in range(Kmax):
            vp, vn = (2*l)*Kmax + kk, (2*l+1)*Kmax + kk
            # E_l = sum p - sum n, oriented i -> j; div at i: +E, at j: -E
            A[i, vp] += 1; A[j, vp] -= 1
            A[i, vn] -= 1; A[j, vn] += 1
    b = np.zeros(nS)
    b[src] = 1; b[snk] = -1
    res = milp(cost, constraints=LinearConstraint(A.tocsr(), b, b),
               integrality=np.ones(nv), bounds=Bounds(0, 1))
    return res.fun


def real_min(src, snk):
    # same open lattice, real E: solve graph Laplacian
    Lg = np.zeros((nS, nS))
    for i, j in links:
        Lg[i, i] += 1; Lg[j, j] += 1; Lg[i, j] -= 1; Lg[j, i] -= 1
    b = np.zeros(nS); b[src] = 1; b[snk] = -1
    phi = np.linalg.lstsq(Lg, b, rcond=None)[0]
    return float(b @ phi)        # = min sum E^2


c0 = Ls//2
print(" pair (L1 distance)   integer min   real min")
for (p, q) in [((1, c0, c0), (2, c0, c0)), ((1, c0, c0), (3, c0, c0)), ((1, c0, c0), (5, c0, c0)),
               ((1, 1, c0), (4, 4, c0)), ((1, 1, 1), (5, 5, 5))]:
    L1 = sum(abs(a-b2) for a, b2 in zip(p, q))
    print(f"  {p}->{q} L1={L1:2d}   {int_min(idx(*p), idx(*q)):8.3f}   {real_min(idx(*p), idx(*q)):8.4f}")
print("=> integer flux without a magnetic (plaquette) term: energy = J x L1 distance (linear string),"
      " real flux: bounded, Coulomb-like.")

print("\n=== D. Order n ===")
# G_eff from J = kappa t (M/t)^n and J = 2 pi G_eff m^2/d, m = M/c^2, t = hbar c/(2d)
for n in [0, 1, 2, 3]:
    Ms = np.array([6e-3, 12e-3, 1.0, 2.0])   # eV
    d = 84e-6
    t = hbarc_eVm/(2*d)
    J = t*(Ms/t)**n                           # kappa = 1, energies in eV
    Geff_rel = J/Ms**2                        # G_eff proportional to J d / m^2
    print(f"n={n}: G_eff(M)/G_eff(6 meV) for M = 6,12 meV,1,2 eV: {np.round(Geff_rel/Geff_rel[0], 6)}")
print("n=2: u''(0) = 2 J d/m^2 = 4 kappa c^3 d^2/hbar (lattice only); = 4 pi G  <=>  kappa d^2 = pi lP^2")

print("\n=== E. Rotor series U1(p) ===")
# G2L = -y^2/2 + y^3 + g4 y^4 (g4 unknown); check orders p^2, p^3 (independent of g4)
for g4 in [0.0, 1.0, -2.0]:
    ps = np.array([1e-3, 2e-3, 4e-3])*a0
    out = []
    for p in ps:
        dd = p/B
        y = dd/np.sqrt(1-6*dd)
        U1 = 2*B**2*(y*dd + (-y**2/2 + y**3 + g4*y**4)) - p**2/2
        out.append(U1)
    out = np.array(out)
    # remove p^2/2 and p^3/(3 a0), the remainder should scale as p^4
    rem = out - ps**2/2 - ps**3/(3*a0)
    print(f"g4={g4:+.1f}: U1/(p^2/2) = {np.round(out/(ps**2/2), 6)};  remainder/(p^4/a0^2) = {np.round(rem/(ps**4/a0**2), 4)}")
# quadratic coefficient as function of the quadratic coefficient g2 of G2L (tangence: g2 = -1/2)
for g2 in [-0.5, -0.4, 0.0]:
    p = 1e-6*a0
    dd = p/B
    y = dd/np.sqrt(1-6*dd)
    U1 = 2*B**2*(y*dd + g2*y**2) - p**2/2
    print(f"g2={g2:+.2f}: U1''(0) coefficient (U1/p^2*2) = {U1/p**2*2:.6f}   (formula 2(1+g2)*2 - 1 = {4*(1+g2)-1:.3f})")
