"""Q1/Q2/Q5: two-body surrogate of the note's mobile pair (pp. 17-18) and the kinetic stiffness of lambda.
Surrogate: A and B hop with t on the simple cubic lattice, on-site attraction U(t) = 31/15 - c t^2 (units J_c),
c fixed so that the threshold is the note's 0.25408 ('only mixed exchanges switch off'). Not the note's H_c.
(A) binding, size, separation probability vs the note's table p.18; (B) exact diagonalisation on L^3 tori;
(C) cell-level dictionary vs criticality; (D) kinetic stiffness of a two-state internal label (Fisher-Rao)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1244/V")
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from scipy.optimize import brentq
from lib1244 import *

out = []; p = out.append
CQ = (U_MIX - 4 * TC_MIX / W_WATSON) / TC_MIX**2
U = lambda t: U_MIX - CQ * t**2
p(f"surrogate: U(t) = 31/15 - {CQ:.4f} t^2 ; U(0) = {U(0):.5f}, U(t_c) = {U(TC_MIX):.5f} ; "
  f"pure contact U = 31/15 would give t_c = {U_MIX*W_WATSON/4:.5f} (note 0.25408)")

p("\n== (A) table p.18 : t/J_c, b, size (cells), P_sep ; note values in brackets ==")
for t, bn, sn, chin in TABLE_P18:
    b, s, ps = pair_size_psep(t, U(t))
    p(f"t = {t:.2f}: b = {b:.5f} [{bn}]  size = {s:.3f} [{sn}]  P(A,B on different cells) = {ps:.4f}  "
      f"x/b = {t/b:.3f}, sqrt = {np.sqrt(t/b):.3f}")

p("\n== (B) exact diagonalisation of the relative problem (zero total momentum) on L^3 tori ==")
def ed(L, t, Uv):
    N = L**3
    idx = np.arange(N).reshape(L, L, L)
    rows, cols, vals = [], [], []
    for ax in range(3):
        nb = np.roll(idx, -1, axis=ax).ravel()
        rows += list(idx.ravel()) + list(nb); cols += list(nb) + list(idx.ravel())
        vals += [-2 * t] * (2 * N)
    H = sp.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsr()
    H = H - Uv * sp.csr_matrix(([1.0], ([0], [0])), shape=(N, N))
    w, v = spl.eigsh(H, k=1, which='SA')
    psi = v[:, 0]
    r = np.array(np.meshgrid(*[np.minimum(np.arange(L), L - np.arange(L))] * 3, indexing='ij')).reshape(3, -1)
    r2 = (r**2).sum(0)
    return -12 * t - w[0], np.sqrt((r2 * psi**2).sum()), 1 - psi[0]**2
for t in (0.10, 0.20, 0.24):
    b_ex, s_ex, ps_ex = pair_size_psep(t, U(t))
    for L in (12, 20, 28):
        b, s, ps = ed(L, t, U(t))
        p(f"t = {t:.2f}, L = {L:2d}: b = {b:.5f} (infinite lattice {b_ex:.5f}), size = {s:.4f} ({s_ex:.4f}), P_sep = {ps:.5f} ({ps_ex:.5f})")

p("\n== (C) cell-level dictionary ('active = A and B in the same cell') against criticality ==")
p("v27: eps_G = 2(1-lambda)/lambda must stay below ~1.3e-4  =>  1 - lambda <= 6.5e-5.")
for t in (0.001, 0.003, 0.01, 0.03, 0.1, 0.2):
    b, s, ps = pair_size_psep(t, U(t))
    p(f"t/J_c = {t:<6}: P_sep = {ps:.3e} ; eps_G = {2*ps/(1-ps):.3e} ; small-t estimate 24 t^2/U^2 = {24*t**2/U(t)**2:.3e}")
tmax = brentq(lambda t: pair_size_psep(t, U(t))[2] - 6.5e-5, 1e-4, 0.05)
p(f"=> criticality with the cell-level reading needs t/J_c <= {tmax:.4f}, i.e. K = 0.618 x^2 J_c <= {K_COEF*tmax**2:.2e} J_c")
p("Note p.12 (model where all interaction switches off): Pr(n_A != 1) >= 0.1018 for any t != 0 => lambda <= 0.898,")
p(f"eps_G >= {2*0.1018/0.8982:.3f}: excluded by four orders of magnitude.")

p("\n== (D) kinetic stiffness of a two-state label carried by mobile pairs ==")
p("Internal state sqrt(lambda)|bound> + sqrt(1-lambda)|unbound>, lambda = sin^2(pi u/2), CM hopping t_cm on a chain.")
L = 4000; xs = np.arange(L)
for w_ in (5.0, 20.0, 80.0):
    u = 0.5 * (1 + np.tanh((xs - L / 2) / w_))
    psi = np.stack([np.sin(np.pi * u / 2), np.cos(np.pi * u / 2)])
    Ekin = np.sum(np.sum((psi[:, 1:] - psi[:, :-1])**2, axis=0))          # t_cm = 1, a = 1
    Ecl = (np.pi**2 / 4) * np.sum(np.diff(u)**2)
    # mixture reading: two species condensed, densities lambda and 1-lambda (von Weizsacker on the lattice)
    lam = np.sin(np.pi * u / 2)**2
    Emix = np.sum((np.sqrt(lam[1:]) - np.sqrt(lam[:-1]))**2 + (np.sqrt(1 - lam[1:]) - np.sqrt(1 - lam[:-1]))**2)
    p(f"wall width {w_:5.1f} cells: E_kin/(pi^2/4 sum du^2) = {Ekin/Ecl:.6f} ; mixture/coherent = {Emix/Ekin:.6f}")
p("=> (K_u/2)(grad u)^2 with K_u = (pi^2/2) n t_cm a^2 = pi^2 hbar^2 n/(4M) exactly (Fisher-Rao / Fubini-Study),")
p("   finite at the pole lambda -> 0 (in lambda: K_lambda = K_u/(2 pi^2 lambda(1-lambda))). Same form as 1235 (d4).")
lam0 = 1e-3; eps = 1e-6
p(f"pole check: lambda = {lam0}: kinetic coefficient of (grad lambda)^2 = (n t a^2/4)[1/lambda + 1/(1-lambda)] "
  f"= {0.25*(1/lam0+1/(1-lam0)):.2f} (n t a^2) ; Fisher-Rao K_u/(2pi^2 lambda(1-lambda)) with K_u=(pi^2/2) n t a^2: "
  f"{(np.pi**2/2)/(2*np.pi**2*lam0*(1-lam0)):.2f}")
open("v2_pairs_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
