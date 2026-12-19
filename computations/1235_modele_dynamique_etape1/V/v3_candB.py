"""Q3 - candidate B: trios hopping on the rotor lattice.
(a) BCS on a cubic lattice (t, pitch d = 1, hbar = 1): phase stiffness from a pair twist = (1/4) x-bond kinetic energy,
    -> n/(4 m*) in the dilute limit (Gor'kov form), bounded by the kinetic energy (Scalapino-White-Zhang).
(b) Dirac point (honeycomb, mu = 0): stiffness proportional to the gap (Kopnin-Sonin j = e|Delta|k/pi).
(c) hard-core pairs = spin-1/2 XXZ (J_xy = 2 t_b, J_z = V): the volume term vanishes only at V = -2 t_b (ferromagnetic SU(2)).
(d) scales: what t and d give K_u ; causality and domain growth ; meV trios at the Planck pitch."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1235/V")
import numpy as np
from itertools import combinations
from lib1235 import *

out = []
p = out.append

# ---------------- (a) cubic lattice BCS ----------------
p("== (a) cubic lattice, uniform s-wave pairing Delta, pair twist Q along x (t = d = hbar = 1) ==")
L = 48
k1 = 2 * np.pi * np.arange(L) / L
kx, ky, kz = np.meshgrid(k1, k1, k1, indexing='ij')


def E_twist(Q, mu, Delta):
    xs = -2 * (np.cos(kx) * np.cos(Q / 2) + np.cos(ky) + np.cos(kz)) - mu
    xa = 2 * np.sin(kx) * np.sin(Q / 2)
    Ek = np.sqrt(xs**2 + Delta**2)
    assert np.all(np.abs(xa) < Ek), "depairing"
    return np.mean(xs - Ek)          # per site, up to the constant Delta^2/U


p(" mu     Delta   n/site   D_s(twist)   (1/4)<-K_x>   n/(4m*) [m*=1/2t]   D_s/(n/4m*)")
for mu, Delta in [(-5.5, 0.3), (-5.0, 0.3), (-4.0, 0.5), (-2.0, 0.5), (0.0, 0.5), (0.0, 1.5)]:
    h = 1e-3
    Ds = (E_twist(h, mu, Delta) - 2 * E_twist(0, mu, Delta) + E_twist(-h, mu, Delta)) / h**2
    xs = -2 * (np.cos(kx) + np.cos(ky) + np.cos(kz)) - mu
    v2 = 0.5 * (1 - xs / np.sqrt(xs**2 + Delta**2))
    n = np.mean(2 * v2)
    Kx = np.mean(2 * np.cos(kx) * 2 * v2)          # <-K_x> per site: sum over spins of 2t cos(kx) n_k
    p(f"{mu:5.1f} {Delta:6.2f} {n:8.4f} {Ds:12.5f} {Kx/4:13.5f} {n*2/4:16.5f} {Ds/(n*2/4):14.3f}")
p("-> D_s = (1/4) x-bond kinetic energy exactly (BCS mean field, no paramagnetic term) ; -> n hbar^2/(4 m*) at low filling [D, N]")

# ---------------- (b) honeycomb, Dirac point ----------------
p("\n== (b) honeycomb lattice at the Dirac point (mu = 0), on-site pairing Delta, twist Q along x ==")
N = 600
a1 = np.array([1.5, np.sqrt(3) / 2]); a2 = np.array([1.5, -np.sqrt(3) / 2])
b1 = 2 * np.pi * np.array([1 / 3, 1 / np.sqrt(3)]); b2 = 2 * np.pi * np.array([1 / 3, -1 / np.sqrt(3)])
i1, i2 = np.meshgrid((np.arange(N) + 0.5) / N, (np.arange(N) + 0.5) / N, indexing='ij')
KX = i1 * b1[0] + i2 * b2[0]; KY = i1 * b1[1] + i2 * b2[1]
deltas = np.array([[1.0, 0.0], [-0.5, np.sqrt(3) / 2], [-0.5, -np.sqrt(3) / 2]])


def fk(kx_, ky_):
    return -sum(np.exp(1j * (kx_ * dx + ky_ * dy)) for dx, dy in deltas)


def E_honey(Q, Delta, mu=0.0):
    # BdG 4x4 per k for basis (c_{k+Q/2,A,up}, c_{k+Q/2,B,up}, c^+_{-k+Q/2,A,dn}, c^+_{-k+Q/2,B,dn})
    fp = fk(KX + Q / 2, KY)
    fm = fk(-KX + Q / 2, -KY)
    H = np.zeros(KX.shape + (4, 4), complex)
    H[..., 0, 1] = fp; H[..., 1, 0] = np.conj(fp)
    H[..., 0, 0] = H[..., 1, 1] = -mu
    # hole block: -h(-k+Q/2)^T
    H[..., 2, 3] = -fm; H[..., 3, 2] = -np.conj(fm)
    H[..., 2, 2] = H[..., 3, 3] = mu
    H[..., 0, 2] = H[..., 1, 3] = H[..., 2, 0] = H[..., 3, 1] = Delta
    w = np.linalg.eigvalsh(H.reshape(-1, 4, 4))
    return np.sum(np.where(w < 0, w, 0)) / (N * N) + 2 * (-mu)   # per unit cell (+ trace of h(-k+Q/2)-mu)


p(" Delta/t    D_s (per cell)   D_s/Delta")
res = []
for Delta in [0.02, 0.05, 0.1, 0.2, 0.4]:
    h = 2e-3
    Ds = (E_honey(h, Delta) - 2 * E_honey(0, Delta) + E_honey(-h, Delta)) / h**2
    res.append((Delta, Ds))
    p(f" {Delta:6.3f}   {Ds:12.5e}   {Ds/Delta:9.4f}")
p("(doped, mu = 0.5 t, for comparison)")
for Delta in [0.05, 0.1, 0.2]:
    h = 2e-3
    Ds = (E_honey(h, Delta, 0.5) - 2 * E_honey(0, Delta, 0.5) + E_honey(-h, Delta, 0.5)) / h**2
    p(f" {Delta:6.3f}   {Ds:12.5e}   {Ds/Delta:9.4f}")
p("-> at the Dirac point the stiffness is proportional to the gap (Kopnin-Sonin) ; away from it, it tends to the Drude (kinetic) value [N]")

# ---------------- (c) hard-core pairs and the XXZ map ----------------
p("\n== (c) hard-core pairs on a ring, H = -t_b sum (b+_i b_j + h.c.) + V sum n_i n_j : ground energy vs filling ==")
Lr = 12


def ground_energies(tb, V):
    E = []
    for Np in range(Lr + 1):
        states = [sum(1 << i for i in c) for c in combinations(range(Lr), Np)]
        idx = {s: i for i, s in enumerate(states)}
        H = np.zeros((len(states), len(states)))
        for s in states:
            i = idx[s]
            occ = [(s >> j) & 1 for j in range(Lr)]
            H[i, i] = V * sum(occ[j] * occ[(j + 1) % Lr] for j in range(Lr))
            for j in range(Lr):
                jp = (j + 1) % Lr
                if occ[j] != occ[jp]:
                    s2 = s ^ (1 << j) ^ (1 << jp)
                    # hard-core bosons: no sign
                    H[idx[s2], i] += -tb
        E.append(np.linalg.eigvalsh(H)[0])
    return np.array(E)


for V in [-2.0, -1.0, 0.0, 2.0]:
    E = ground_energies(1.0, V)
    Np = np.arange(Lr + 1)
    lin = E[0] + (E[-1] - E[0]) * Np / Lr          # straight line between empty and full lattices
    dev = E - lin
    p(f"V = {V:+.1f} t_b : max |E0(N) - linear| = {np.max(np.abs(dev)):.3e} t_b ; at half filling {dev[Lr//2]:+.4f} t_b "
      f"(per bond {dev[Lr//2]/Lr:+.4f}) ; mean-field -(2t_b+V) lam(1-lam) per bond = {-(2+V)*0.25:+.4f}")
p("-> the empty and full lattices (the two GKR phases) are joined without any volume term only at V = -2 t_b, "
  "the ferromagnetic SU(2) point (attraction, edge of phase separation) [D, N]")

# ---------------- (d) scales ----------------
p("\n== (d) scales for a stiffness carried by lattice carriers ==")
p("spin-1/2 ferromagnetic exchange J at pitch d: K = pi^2 J/(4 d) (1233) ; magnon max group velocity v = J d/hbar")
p("=> v = (4/pi^2) K d^2 / hbar  ;  K_u fixes d once v is fixed")
for name, v in [("domain growth 23 km/s", 23.3e3), ("c", C)]:
    d = np.sqrt(np.pi**2 * HBAR * v / (4 * KU))
    J = 4 * KU * d / np.pi**2
    p(f"  v = {name:22s}: d = {d:.3g} m = {d/LP:.3g} l_P ; J = {J:.3g} J = {J/EV:.3g} eV ; energy density J/d^3 = {J/d**3:.3g} J/m^3 = {J/d**3/EPS_L:.3g} eps_L")
dP = np.sqrt(np.pi) * LP
JP = 4 * KU * dP / np.pi**2
vP = JP * dP / HBAR
p(f"  Planck pitch d = sqrt(pi) l_P (kappa_l = 1) = {dP:.3g} m : J needed = {JP:.3g} J = {JP/EV:.3g} eV ; "
  f"v = {vP:.3g} m/s ; time to sweep 300 kpc = {300*KPC/vP/YR:.3g} yr")
Kmev = np.pi**2 * EPS_P / (4 * dP)
p(f"  meV trios at the Planck pitch: J = eps_p = 0.56 meV -> K = {Kmev:.3g} J/m = {Kmev/KU:.3g} K_u ; "
  f"pitch needed with J = eps_p: {np.pi**2*EPS_P/(4*KU):.3g} m = {np.pi**2*EPS_P/(4*KU)/LP:.3g} l_P")
p(f"  K_u in Planck units: K_u G/c^4 = {KU*G/C**4:.3g} ; sqrt(hbar c/K_u) = {np.sqrt(HBARC/KU):.3g} m = {np.sqrt(HBARC/KU)/LP:.3g} l_P")
p("\ncarriers = the charge itself (B1): K <= (pi^2/4) hbar^2 n/m_I with m_I the inertial mass of the charge quantum (f-sum / Leggett)")
p("  -> identical to candidate A (K_A/K_u ~ 1e-44 for m = 1e-2 eV, rho = 1e-22)")
p("\nrelativistic carriers of density n and energy mu per carrier: K = (pi^2/4) hbar^2 c^2 n/mu")
need = 4 * KU / (np.pi**2 * HBAR**2 * C**2)
p(f"  K_u needs n/mu = {need:.3g} J^-1 m^-3 ; charge (rho=1e-22, m=1e-2 eV): {1e-22/mass_kg(1e-2)/(1e-2*EV):.3g}")
lam_star = np.sqrt(4 * KU_165 / (np.pi**2 * EPS_L))
p(f"  medium of energy density eps_L = {EPS_L:.4g} J/m^3: needs lambda_* = sqrt(4K_u/(pi^2 eps_L)) = {lam_star/KPC:.4f} kpc "
  f"(K_u=3.94e29) ; sqrt(3 kappa) = {np.sqrt(3*KAPPA)/KPC:.4f} kpc ; ratio {lam_star/np.sqrt(3*KAPPA):.4f}")
p(f"  i.e. quanta of mass hbar/(lambda_* c) = {HBARC/lam_star/EV:.3g} eV, density eps_L/mu = {EPS_L/(HBARC/lam_star):.3g} m^-3")

open('v3_candB_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
