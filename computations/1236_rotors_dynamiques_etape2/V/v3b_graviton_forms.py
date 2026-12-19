"""Q3 (continued) - which covariant spatial cohesion keeps the TT graviton inside the light cone, with the covariant
time part h(n.nabla X) (which leaves the clock untouched, v3 (c))?

Family of spatial forms equal to v27's |DX|^2 in the bulk (constant lam, after integration by parts, flat slices):
    S_b = |DX|^2 + b ( D_i X^j D_j X^i - (D_i X^i)^2 )      (b = 0: Bochner = 1235 form ; b = -1: Hodge for an upper-index vector)
Christoffel symbols of the slice metric, TT perturbation, k along z, background X0 constant. Also the variant where the
time part carries a factor (1 + t_c) on the Gamma_0 coupling (to see what balances the light cone).
"""
import numpy as np
from scipy.linalg import eigh

out = []
p = out.append
ep = np.diag([1.0, -1.0, 0.0]); ex = np.array([[0, 1.0, 0], [1.0, 0, 0], [0, 0, 0]])
H = np.zeros((3, 3, 5)); H[:, :, 0] = ep; H[:, :, 1] = ex
dX = np.zeros((3, 5)); dX[0, 2] = dX[1, 3] = dX[2, 4] = 1.0
kz = np.array([0, 0, 1.0])


def vD(i, a, X0):
    """D_i X^a symbol (divided by i): k_i dX^a + Gamma^a_{ik} X0^k ; Gamma^a_ik = (1/2)(k_i h_ak + k_k h_ai - k_a h_ik)"""
    return kz[i] * dX[a] + 0.5 * (kz[i] * np.einsum('kf,k->f', H[a], X0) + X0[2] * H[a, i] - kz[a] * np.einsum('kf,k->f', H[i], X0))


def build(X0, b, tfac=1.0):
    T = np.zeros((5, 5)); S = np.zeros((5, 5))
    T[:2, :2] += 4 * np.eye(2); S[:2, :2] += 4 * np.eye(2)
    for a in range(3):
        v = dX[a] + tfac * 0.5 * np.einsum('kf,k->f', H[a], X0)
        T += np.outer(v, v)
    V = [[vD(i, a, X0) for a in range(3)] for i in range(3)]
    for i in range(3):
        for a in range(3):
            S += np.outer(V[i][a], V[i][a])
            S += b * 0.5 * (np.outer(V[i][a], V[a][i]) + np.outer(V[a][i], V[i][a]))
    dv = sum(V[i][i] for i in range(3))
    S -= b * np.outer(dv, dv)
    return T, S


rng = np.random.default_rng(3)
dirs = [d / np.linalg.norm(d) for d in rng.normal(size=(300, 3))] + [np.array([0, 0, 1.0]), np.array([1.0, 0, 0])]
p("max over 302 directions of v/c - 1 (TT graviton + rotor), r = C|X0|^2/A")
for b in [-1.0, -0.5, 0.0, 0.5, 1.0]:
    row = []
    for r in [1e-6, 1e-4, 1e-2]:
        vmax, vmin = -1, 9
        for d in dirs:
            T, S = build(d * np.sqrt(r), b)
            w = eigh(S, T, eigvals_only=True)
            v = np.sqrt(np.clip(w, 0, None)); vmax = max(vmax, v.max()); vmin = min(vmin, v.min())
        row.append(f"r={r:.0e}: {vmax - 1:+.2e} ({(vmax - 1) / r:+.4f} r; {(vmax - 1) / np.sqrt(r):+.3f} sqrt r), min {vmin - 1:+.1e}")
    p(f"b = {b:+.1f}: " + " | ".join(row))
p("\nb = 0 (fully covariant): excess = r/16 exactly (linear in r, no degenerate splitting); b != 0: sqrt(r) splitting.")
p("Check X0 along k (Gamma_0 coupling vanishes for TT): b = 0 gives speed^2 = 1 + r/8 :")
T, S = build(np.array([0, 0, 1.0]) * 1e-2, 0.0)
w = eigh(S, T, eigvals_only=True)
p(f"  r = 1e-4, X0 // k : max v^2 - 1 = {w.max() - 1:.4e}  (r/8 = {1e-4 / 8:.4e})")

open('/home/claude/gkr/dossier_1236/V/v3b_graviton_forms_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
