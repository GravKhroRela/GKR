"""Q3 (final) - joint principal symbol of (TT graviton h+, hx ; clock pi in the decoupling limit ; state field u ;
transverse vacuum polarization P_T) on a constant background X0 with a wall coupling a = lam'(u) P_c (dX = dP_v + a du).

Three ways of writing the cohesion (coefficient C = 4 pi G kappa lam):
  NC  : non-covariant  -(C/2)|DX|^2 (Bochner, upper index) + (C/2)|dP_v/dt|^2      (inertia on P_v only)
  COV : 1235 form      -(C/2) g^{mn} h_ab nabla_m X^a nabla_n X^b                    (upper-index vector, projected)
  MAX : one-form X_mu tangent to the slices, -(C/2)[ (1/2) F_mn F^mn + (nabla^m X_m)^2 ],  F = dX
Fourier conventions: d_t -> -i w, d_j -> i k_j, k = z-hat, |k| = 1; pi~ = k pi ; dX = i Y (Y real).
Lagrangian symbol  L = w^2 T + w B + S ; characteristic speeds from det(w^2 T + w B + S) = 0.
"""
import numpy as np
from scipy.linalg import eig

out = []
p = out.append
ep = np.diag([1.0, -1.0, 0.0]); ex = np.array([[0, 1.0, 0], [1.0, 0, 0], [0, 0, 0]])
kz = np.array([0, 0, 1.0])
# field order: 0 h+, 1 hx, 2 pi~, 3 P_T,x, 4 P_T,y, 5 u
NF = 6
Hm = np.zeros((3, 3, NF)); Hm[:, :, 0] = ep; Hm[:, :, 1] = ex


def Yvec(a):
    """Y_i as linear map on fields: P_T (x, y) + a_i u"""
    Y = np.zeros((3, NF)); Y[0, 3] = 1.0; Y[1, 4] = 1.0
    Y[:, 5] += a
    return Y


def add_sq(M, v, w=None, coef=1.0):
    if w is None:
        M += coef * np.outer(v, v)
    else:
        M += coef * 0.5 * (np.outer(v, w) + np.outer(w, v))


def symbol(form, X0, a, Ag=1.0, Kk=1.0, Ku=1.0, Cc=1.0, jb=1.0):
    T = np.zeros((NF, NF)); Bw = np.zeros((NF, NF)); S = np.zeros((NF, NF))
    T[0, 0] = T[1, 1] = 4 * Ag; S[0, 0] = S[1, 1] = -4 * Ag                    # GR TT
    T[2, 2] = Kk; S[2, 2] = -Kk                                                 # khronon, lam_kh = alpha
    T[5, 5] = Ku; S[5, 5] = -Ku                                                 # state field
    Y = Yvec(a)
    if form == "MAX":
        # F_0i = w Y_i + k_i (X0.k) pi~ ; (1/2)F_ij F_ij = |Y|^2 - (k.Y)^2 ; div = -[w (X0.k) pi~ + k.Y]
        pv = np.zeros(NF); pv[2] = X0 @ kz
        for i in range(3):
            # (w Y_i + kz_i X0z pi)^2 = w^2 Y_i^2 + 2 w Y_i kz_i X0z pi + (kz_i X0z pi)^2
            add_sq(T, Y[i], coef=Cc * jb)
            Bw += Cc * jb * (np.outer(Y[i], kz[i] * pv) + np.outer(kz[i] * pv, Y[i]))
            add_sq(S, kz[i] * pv, coef=Cc * jb)
            add_sq(S, Y[i], coef=-Cc)
        kY = kz @ Y
        add_sq(S, kY, coef=+Cc)
        # - div^2 = -(w pv + kY)^2
        add_sq(T, pv, coef=-Cc)
        Bw -= Cc * (np.outer(pv, kY) + np.outer(kY, pv))
        add_sq(S, kY, coef=-Cc)
    else:
        # upper-index vector; time part
        for aa in range(3):
            if form == "COV":
                v = Y[aa] + 0.5 * np.einsum('kf,k->f', Hm[aa], X0)
            else:   # NC: inertia on P_v only
                v = Y[aa].copy(); v[5] = 0.0
            add_sq(T, v, coef=Cc * jb)
        for i in range(3):
            for aa in range(3):
                v = kz[i] * Y[aa] + 0.5 * (kz[i] * np.einsum('kf,k->f', Hm[aa], X0) + X0[2] * Hm[aa, i]
                                           - kz[aa] * np.einsum('kf,k->f', Hm[i], X0))
                add_sq(S, v, coef=-Cc)
    return T, Bw, S


def char_speeds(T, Bw, S):
    n = T.shape[0]
    Am = np.block([[np.zeros((n, n)), np.eye(n)], [-S, -Bw]])
    Bm = np.block([[np.eye(n), np.zeros((n, n))], [np.zeros((n, n)), T]])
    w = eig(Am, Bm, right=False)
    w = w[np.isfinite(w)]
    re = w[np.abs(w.imag) < 1e-7 * (1 + np.abs(w.real))].real
    nim = np.sum(np.abs(w.imag) >= 1e-7 * (1 + np.abs(w.real)))
    return np.abs(re), nim


rng = np.random.default_rng(11)
p("random constant backgrounds: X0 = sqrt(r) * unit, wall coupling a = sqrt(eps) * unit (a along a random direction),")
p("coefficients Ag, Kk, Ku, C drawn in [0.3, 3]; 400 draws per line")
for form in ["NC", "COV", "MAX"]:
    for r, e in [(1e-6, 0.0), (0.0, 1e-6), (1e-6, 1e-6), (1e-4, 1e-4), (1e-2, 1e-2)]:
        vmax, vmin, nimag = 0.0, 9.0, 0
        for _ in range(400):
            d = rng.normal(size=3); d /= np.linalg.norm(d)
            g = rng.normal(size=3); g /= np.linalg.norm(g)
            Ag, Kk, Ku, Cc = rng.uniform(0.3, 3.0, size=4)
            T, Bw, S = symbol(form, d * np.sqrt(r), g * np.sqrt(e * Ku / Cc), Ag, Kk, Ku, Cc)
            v, nim = char_speeds(T, Bw, S)
            vmax = max(vmax, v.max()); vmin = min(vmin, v.min()); nimag += nim
        p(f"{form:3s}  r = {r:6.0e}, eps = {e:6.0e}: max v/c - 1 = {vmax - 1:+.3e}, min v/c - 1 = {vmin - 1:+.3e}, complex roots: {nimag}")
p("\n-- inertia J_b = jb kappa > kappa carried by the full electric part / dX/dt --")
for form in ["COV", "MAX"]:
    for jb in [1.0, 1.5, 4.0]:
        for r, e in [(1e-6, 1e-6), (1e-4, 1e-4)]:
            vmax, nimag = 0.0, 0
            for _ in range(300):
                d = rng.normal(size=3); d /= np.linalg.norm(d)
                g = rng.normal(size=3); g /= np.linalg.norm(g)
                Ag, Kk, Ku, Cc = rng.uniform(0.3, 3.0, size=4)
                T, Bw, S = symbol(form, d * np.sqrt(r), g * np.sqrt(e * Ku / Cc), Ag, Kk, Ku, Cc, jb)
                v, nim = char_speeds(T, Bw, S)
                vmax = max(vmax, v.max()); nimag += nim
            p(f"{form:3s} J_b = {jb:3.1f} kappa, r = {r:6.0e}, eps = {e:6.0e}: max v/c - 1 = {vmax - 1:+.3e}, complex roots: {nimag}")
p("\nreading: NC fails by ~ sqrt(eps)/2 (wall, u-P mixing) ; COV is exact for (u, X, clock) but lets the graviton out by"
  " r/16 = kappa lam p^2/c^4 (<= 1.5e-16) ; MAX (one-form, Maxwell + divergence) keeps every characteristic speed equal to c"
  " for all fields at this order [D, N]")

open('/home/claude/gkr/dossier_1236/V/v3c_full_symbol_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
