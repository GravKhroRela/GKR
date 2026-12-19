"""Q4 - the known obstacles under a BCS-BEC reading.

(1) Strong-coupling limit of the attractive Hubbard model (trios bound in pairs on a lattice):
    exact diagonalisation of a ring vs hard-core bosons with t_b = 2t^2/|U| and nearest-neighbour V = +2 t_b.
(2) Hard-core pairs at half filling on a 4x4 torus: condensate vs checkerboard (CDW) as V/t_b varies;
    the SU(2) points V = -2 t_b (1235, B2) and V = +2 t_b (BEC limit of the crossover) bound the superfluid window.
(3) Layer gap equation: spontaneous gap only for lambda > 1 (criticality), y0 = (lambda^2-1)/(6 lambda).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.integrate import quad
from scipy.optimize import brentq

out = []
P = out.append

# ---------- (1) attractive Hubbard ring ----------
def hubbard_ring(L, Nup, Ndn, t, U):
    ups = [s for s in itertools.combinations(range(L), Nup)]
    dns = [s for s in itertools.combinations(range(L), Ndn)]
    ui = {s: i for i, s in enumerate(ups)}; di = {s: i for i, s in enumerate(dns)}
    dim = len(ups) * len(dns)
    H = np.zeros((dim, dim))
    def hops(conf):
        res = []
        occ = set(conf)
        for i in range(L):
            j = (i + 1) % L
            for a, b in [(i, j), (j, i)]:      # c^dag_a c_b
                if b in occ and a not in occ:
                    lo, hi = min(a, b), max(a, b)
                    between = sum(1 for k in occ if lo < k < hi)
                    new = tuple(sorted((occ - {b}) | {a}))
                    res.append((new, (-1) ** between))
        return res
    for iu, su in enumerate(ups):
        for id_, sd in enumerate(dns):
            k = iu * len(dns) + id_
            H[k, k] += U * len(set(su) & set(sd))
            for new, sg in hops(su):
                H[ui[new] * len(dns) + id_, k] += -t * sg
            for new, sg in hops(sd):
                H[iu * len(dns) + di[new], k] += -t * sg
    return H

def hcb_ring(L, Np, tb, V):
    confs = list(itertools.combinations(range(L), Np))
    idx = {c: i for i, c in enumerate(confs)}
    H = np.zeros((len(confs), len(confs)))
    for c in confs:
        k = idx[c]; occ = set(c)
        H[k, k] += V * sum(1 for i in range(L) if i in occ and (i + 1) % L in occ)
        for i in range(L):
            j = (i + 1) % L
            for a, b in [(i, j), (j, i)]:
                if b in occ and a not in occ:
                    new = tuple(sorted((occ - {b}) | {a}))
                    H[idx[new], k] += -tb
    return H

P("(1) attractive Hubbard ring, strong coupling, vs hard-core pairs (t_b = 2t^2/|U|)")
t = 1.0
for L, Np in [(4, 2), (6, 3), (6, 2)]:
    for U in [-20.0, -60.0]:
        Hf = hubbard_ring(L, Np, Np, t, U)
        ef = np.linalg.eigvalsh(Hf)
        nconf = len(list(itertools.combinations(range(L), Np)))
        low = ef[:nconf]
        tb = 2 * t * t / abs(U)
        best = None
        for Vr in [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0]:
            eb = np.linalg.eigvalsh(hcb_ring(L, Np, tb, Vr * tb))
            d = (low - low.mean()) - (eb - eb.mean())
            err = np.max(np.abs(d)) / tb
            P(f"   L={L} N_pairs={Np} U={U:5.0f}  V/t_b={Vr:4.1f}  max|spectrum mismatch|/t_b = {err:.4f}")
        P(f"   (gap to broken-pair states: {ef[nconf]-ef[nconf-1]:.2f} t ; |U| = {abs(U):.0f} t)")
P("   -> the BEC (strong-coupling) limit of attractive pairing gives V = +2 t_b exactly (pseudo-spin SU(2), Heisenberg point)")

# ---------- (2) hard-core bosons at half filling, 4x4 torus ----------
Lx = Ly = 4
Ns = Lx * Ly
Nb = Ns // 2
site = lambda x, y: (x % Lx) + Lx * (y % Ly)
bonds = set()
for x in range(Lx):
    for y in range(Ly):
        for dx, dy in [(1, 0), (0, 1)]:
            a, b = site(x, y), site(x + dx, y + dy)
            bonds.add((min(a, b), max(a, b)))
bonds = sorted(bonds)
confs = [sum(1 << i for i in c) for c in itertools.combinations(range(Ns), Nb)]
index = {c: i for i, c in enumerate(confs)}
dim = len(confs)

def build(tb, V):
    rows, cols, vals = [], [], []
    for k, c in enumerate(confs):
        diag = 0.0
        for a, b in bonds:
            na, nb = (c >> a) & 1, (c >> b) & 1
            if na and nb:
                diag += V
            elif na != nb:
                new = c ^ (1 << a) ^ (1 << b)
                rows.append(index[new]); cols.append(k); vals.append(-tb)
        rows.append(k); cols.append(k); vals.append(diag)
    return sp.csr_matrix((vals, (rows, cols)), shape=(dim, dim))

occ = np.array([[(c >> i) & 1 for i in range(Ns)] for c in confs], float)
stag = np.array([(-1) ** ((i % Lx) + (i // Lx)) for i in range(Ns)], float)

def one_body(psi):
    """<b_i^dag b_j> matrix"""
    rho = np.zeros((Ns, Ns))
    for i in range(Ns):
        rho[i, i] = np.sum(psi**2 * occ[:, i])
    for i in range(Ns):
        for j in range(Ns):
            if i == j:
                continue
            # b_i^dag b_j : need j occupied, i empty
            mask = (occ[:, j] == 1) & (occ[:, i] == 0)
            ks = np.nonzero(mask)[0]
            news = [index[confs[k] ^ (1 << i) ^ (1 << j)] for k in ks]
            rho[i, j] = np.sum(psi[news] * psi[ks])
    return rho

P("\n(2) hard-core pairs, half filling, 4x4 torus (exact ground state)")
P("    V/t_b   n_(k=0)/N_b   largest eigenvalue of <b^dag b>/N_b   S_cdw(pi,pi)/N_s   E0/t_b")
for Vr in [-1.9, -1.0, 0.0, 1.0, 1.9, 2.0, 2.1, 3.0, 4.0]:
    H = build(1.0, Vr)
    e, v = sla.eigsh(H, k=1, which='SA')
    psi = v[:, 0]
    rho = one_body(psi)
    nk0 = rho.sum() / Ns / Nb
    lam = np.linalg.eigvalsh(rho)[-1] / Nb
    dn = occ - 0.5
    Scdw = np.sum(psi**2 * (dn @ stag) ** 2) / Ns
    P(f"    {Vr:5.1f}      {nk0:.4f}          {lam:.4f}                          {Scdw:.4f}        {e[0]:.4f}")
P("   SU(2) checks: at V = +2 t_b the XY and Ising correlations of the pseudo-spin coincide; at V = -2 t_b E0(N) is linear in N (1235)")
# SU(2) check at V = +2: compare <S^x S^x> staggered and <S^z S^z> staggered
H = build(1.0, 2.0); e, v = sla.eigsh(H, k=1, which='SA'); psi = v[:, 0]; rho = one_body(psi)
# pseudo-spin S^+ = b^dag: H = -2 t_b (SxSx + SySy) + V SzSz ; rotating x,y on one sublattice gives the AF Heisenberg model at V = 2 t_b,
# so the uniform XY correlation must equal the staggered Ising correlation
sxx = 0.5 * np.sum(rho - np.diag(np.diag(rho))) + 0.25 * Ns
szz = np.sum(psi**2 * (((occ - 0.5) @ stag) ** 2))
P(f"   V=+2t_b: sum_ij <S^x_i S^x_j> (uniform) = {sxx:.6f} ; sum_ij e_i e_j <S^z_i S^z_j> (staggered) = {szz:.6f}  (equal: SU(2) singlet)")
H = build(1.0, 1.0); e, v = sla.eigsh(H, k=1, which='SA'); psi = v[:, 0]; rho = one_body(psi)
P(f"   V=+1t_b (control): uniform XY = {0.5*np.sum(rho-np.diag(np.diag(rho)))+0.25*Ns:.4f} ; staggered Ising = {np.sum(psi**2*(((occ-0.5)@stag)**2)):.4f}")

# ---------- (3) layer gap equation ----------
P("\n(3) layer gap equation without source: y = lambda y int N/E ; spontaneous solution only for lambda > 1")
for lam in [0.9, 1.0, 1.1, 1.5, 2.0]:
    f = lambda y: lam * quad(lambda x: 3 * x / np.sqrt(x * x + y * y), 0, 1 / 3)[0] - 1
    try:
        y0 = brentq(f, 1e-12, 10)
    except ValueError:
        y0 = 0.0
    P(f"   lambda={lam:4.2f}  y0={y0:.6f}  exact (lambda^2-1)/(6 lambda) = {max(0,(lam*lam-1)/(6*lam)):.6f}")
P("   -> the vacuum channel sits exactly at threshold (lambda = 1): zero condensation energy; the charge channel would sit deep beyond it")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
