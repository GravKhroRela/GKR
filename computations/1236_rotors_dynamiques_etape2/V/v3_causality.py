"""Q3 - principal symbols.
(a) (u, P_v) block at the wall profiles of 1216/1230 (Milky Way, labelled charge in exact static equilibrium):
    covariant cohesion (inertia carried by dX/dt, J_b = kappa) vs non-covariant (inertia on dP_v/dt only) ;
    J_b > kappa with the inertia on dX/dt.
(b) graviton (TT) - rotor block on a background X0 != 0: three ways of writing the cohesion covariantly.
(c) clock (khronon, decoupling limit) - rotor block.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1230/V'); sys.path.insert(0, '/home/claude/gkr/dossier_1236/V')
import numpy as np
from scipy.linalg import eig, eigh
import lib1230 as W
from lib1236 import KAPPA, KU, FOURPIG, C, A0, ALPHA

out = []
p = out.append


def speeds(T, S):
    w = eigh(S, T, eigvals_only=True)
    return np.sqrt(np.clip(w, 0, None))


# ---------------- (a) wall profiles ----------------------------------------------------------
p("== (a) (u, P_v) symbol at Milky Way walls (lib1230: step profile, cold labelled charge in static equilibrium) ==")
p("eps(r) = 4piG kappa lam (lam'(u) P_c)^2 / K_u = kappa lam lam'^2 q^2 / (4 pi G K_u), q the charge field (SI)")
p("non-covariant, J_b = kappa: tangential wave vectors mix u with the transverse P_v along r: v/c = sqrt(1+eps/2+sqrt(eps+eps^2/4))")
p("non-covariant, radial wave vectors (P_v,r frozen by n_vac = 0): v/c = sqrt(1+eps) ; covariant: v/c = 1 for both")
conv = 1e6 / W.KPC_M          # (km/s)^2/kpc -> m/s^2
walls = [(170.0, 20.0, "mince a r_ex"), (180.0, 100.0, "centree ~230 kpc"), (200.0, 200.0, "centree ~300 kpc"),
         (200.0, 600.0, "large, centree ~500 kpc"), (120.0, 60.0, "mince sous r_ex (150 kpc)")]
eps_all = []
for r0, w, name in walls:
    r = np.linspace(r0 + 1e-3 * w, r0 + w * (1 - 1e-3), 4000)
    lam, u, up, upp = W.step_fields(r, r0, w)
    lamu = 0.5 * np.pi * np.sin(np.pi * u)
    qeq, Meq = W.charge_equilibrium(r, lam, lamu * up)
    M = np.minimum(Meq, W.N_MW)          # labelled charge exhausted beyond r_c
    q = W.G * M / r**2 * conv
    eps = KAPPA * lam * lamu**2 * q**2 / (FOURPIG * KU)
    i = np.argmax(eps)
    e = eps[i]
    eps_all.append(e)
    vt = np.sqrt(1 + e / 2 + np.sqrt(e + e**2 / 4))
    p(f"wall {name:26s} (r0 = {r0:5.0f}, w = {w:5.0f} kpc): max eps = {e:.2e} at r = {r[i]:6.1f} kpc (q = {q[i]:.2e} m/s2,"
      f" lam = {lam[i]:.2f}) -> non-covariant v/c = {vt:.6f} (tangential), {np.sqrt(1 + e):.8f} (radial)")
# matrix check of the formulas, and covariant / J_b > kappa
p("matrix check (fields u, P_v transverse component along r, wave vector tangential; a = lam' P_c):")
for e in [1.4e-6, max(eps_all), 1e-2, 0.3]:
    Ku, kl = 1.0, 1.0
    a = np.sqrt(e * Ku / kl)
    S = np.array([[Ku + kl * a**2, kl * a], [kl * a, kl]])
    res = []
    for Jb in [1.0, 3.0, 100.0]:
        Tn = np.diag([Ku, kl * Jb])                         # inertia on dP_v/dt only
        Tc = np.array([[Ku + Jb * kl * a**2, Jb * kl * a], [Jb * kl * a, Jb * kl]])   # inertia on dX/dt, J_b/kappa
        res.append((Jb, speeds(Tn, S).max(), speeds(Tc, S).max(), speeds(Tc, S).min()))
    p(f"  eps = {e:8.2e}: " + " ; ".join(f"J_b={jb:g}k: non-cov {vn:.7f}, on dX/dt max {vc:.7f} min {vm:.4f}"
                                          for jb, vn, vc, vm in res))
p("-> the v27 example 1.0006 is eps ~ 1.4e-6; the walls of 1216/1230 give eps up to the value above. Inertia on dP_v/dt only:"
  " front > c for every J_b (excluded). Inertia on dX/dt (J_b >= kappa): all speeds in [c sqrt(kappa/J_b), c]; J_b = kappa"
  " (covariant) gives exactly c [D, N]")

# ---------------- (b) graviton - rotor --------------------------------------------------------
p("\n== (b) TT graviton - rotor symbol on a constant background X0 (flat, wave vector along z) ==")
p("L_GR = A sum_ij (hdot_ij^2 - (grad h_ij)^2), cohesion coefficient C = 4piG kappa lam ; ratio r = C|X0|^2/A = 16 kappa lam p^2/c^4")
ep = np.diag([1.0, -1.0, 0.0])
ex = np.array([[0, 1.0, 0], [1.0, 0, 0], [0, 0, 0]])
# field vector: (h+, hx, dX1, dX2, dX3)


def hmat(coef_h):
    """returns 3x3 matrix-valued linear map: h_ij as combination of (h+, hx)"""
    return coef_h[0] * ep + coef_h[1] * ex


def basis_h(n):
    e = np.zeros(5); e[n] = 1.0; return e


def build(X0, form, Acoef=1.0, Ccoef=1.0):
    T = np.zeros((5, 5)); S = np.zeros((5, 5))
    T[:2, :2] += 4 * Acoef * np.eye(2); S[:2, :2] += 4 * Acoef * np.eye(2)
    kz = np.array([0, 0, 1.0])
    # h_ij(field) linear: H[i][j] is a 5-vector
    H = np.zeros((3, 3, 5))
    H[:, :, 0] = ep; H[:, :, 1] = ex
    dX = np.zeros((3, 5)); dX[0, 2] = dX[1, 3] = dX[2, 4] = 1.0
    # time part
    for a in range(3):
        if form in ("cov", "cov_space_hodge"):
            v = dX[a] + 0.5 * np.einsum('kf,k->f', H[a], X0)
        else:
            v = dX[a].copy()
        T += Ccoef * np.outer(v, v)
    # space part
    if form in ("cov", "lie_bochner"):
        for i in range(3):
            for a in range(3):
                v = kz[i] * dX[a] + 0.5 * (kz[i] * np.einsum('kf,k->f', H[a], X0) + X0[2] * H[a, i]
                                           - kz[a] * np.einsum('kf,k->f', H[i], X0))
                S += Ccoef * np.outer(v, v)
    else:   # Hodge form for a one-form X_a: |curl X|^2 + (div X)^2 ; div has h^{ij}Gamma^k_ij X_k = 0 for TT, curl no Gamma
        for i in range(3):
            for a in range(3):
                v = kz[i] * dX[a] - kz[a] * dX[i]
                S += 0.5 * Ccoef * np.outer(v, v)
        v = np.einsum('i,if->f', kz, dX)
        S += Ccoef * np.outer(v, v)
    return T, S


rng = np.random.default_rng(1)
names = {"cov": "covariant g^{mn} h_ab nabla X nabla X (1235)", "lie_bochner": "Lie time + Bochner |DX|^2 space (v27 static form)",
         "cov_space_hodge": "covariant time + Hodge space (one-form)", "lie_hodge": "Lie time + Hodge space (one-form)"}
for form in ["cov", "lie_bochner", "cov_space_hodge", "lie_hodge"]:
    worst, best = -1.0, 9.0
    for r in [1e-4, 1e-3, 1e-2]:
        vmax_all, vmin_all = [], []
        for _ in range(200):
            d = rng.normal(size=3); d /= np.linalg.norm(d)
            X0 = d * np.sqrt(r)
            T, S = build(X0, form)
            v = speeds(T, S)
            vmax_all.append(v.max()); vmin_all.append(v.min())
        worst = max(worst, (max(vmax_all) - 1) / r)
        p(f"  {names[form]:52s} r = {r:6.0e}: max v/c - 1 = {max(vmax_all) - 1:+.3e} ({(max(vmax_all) - 1) / r:+.4f} r),"
          f" min v/c - 1 = {min(vmin_all) - 1:+.3e}")
pmax = A0
rphys = 16 * KAPPA * pmax**2 / C**4
p(f"physical scale: r = 16 kappa p^2/c^4 <= {rphys:.2e} (p = a0, lam = 1)  ->  graviton excess <= {rphys / 16:.1e} for the"
  " Bochner forms (v/c - 1 = kappa lam p^2/c^4 for X0 along k), none for the Hodge form at this order")

# ---------------- (c) khronon - rotor (decoupling limit) --------------------------------------
p("\n== (c) clock (khronon pi, decoupling limit, lam_kh = alpha) - rotor symbol, background X0 ==")
p("L = (P alpha/2)[(grad pi_dot)^2 - (Lap pi)^2] + (C/2)|kinetic|^2 - (C/2)|grad dX|^2 ; variables (pi~ = k pi, Y = -i dX)")


def khronon_speeds(X0, form, r):
    # quadratic form  Lq = w^2 T + w k Bm + k^2 Sm  (Lagrangian), fields (pi~, Y1, Y2, Y3); k along z
    T = np.zeros((4, 4)); Bm = np.zeros((4, 4)); Sm = np.zeros((4, 4))
    T[0, 0] += 1.0; Sm[0, 0] -= 1.0                      # P alpha = 1
    kz = np.array([0, 0, 1.0])
    for a in range(3):
        # kinetic vector: w*Y_a  + (Lie only) * ( - k k_a (k.X0) pi~ )
        vw = np.zeros(4); vw[1 + a] = 1.0
        vk = np.zeros(4)
        if form == "lie":
            vk[0] = -kz[a] * X0[2]
        T += r * np.outer(vw, vw)
        Bm += r * (np.outer(vw, vk) + np.outer(vk, vw))
        Sm += r * np.outer(vk, vk)
        # gradient energy of Y
        vg = np.zeros(4); vg[1 + a] = 1.0
        Sm -= r * np.outer(vg, vg)
    # EOM: (w^2 T + w Bm + Sm) phi = 0 with k = 1 -> companion linearisation
    n = 4
    Amat = np.block([[np.zeros((n, n)), np.eye(n)], [-Sm, -Bm]])
    Bmat = np.block([[np.eye(n), np.zeros((n, n))], [np.zeros((n, n)), T]])
    w = eig(Amat, Bmat, right=False)
    w = w[np.isfinite(w)]
    return np.abs(w.real[np.abs(w.imag) < 1e-9])


for form in ["cov", "lie"]:
    for r in [1e-4, 1e-3, 1e-2]:
        vs = []
        for _ in range(200):
            d = rng.normal(size=3); d /= np.linalg.norm(d)
            vs.append(khronon_speeds(d, form, r))
        vs = np.concatenate(vs)
        p(f"  time part {('covariant h(n.nabla X)' if form == 'cov' else 'Lie derivative along n'):26s} r = C|X0|^2/(P alpha) = {r:6.0e}:"
          f" max v/c - 1 = {vs.max() - 1:+.3e}, min v/c - 1 = {vs.min() - 1:+.3e}")
rk = 2 * KAPPA * A0**2 / (ALPHA * C**4)
p(f"physical scale: r = C|X0|^2/(P alpha) = 2 kappa p^2/(alpha c^4) <= {rk:.1e} (p = a0)")
p("-> covariant time part: no clock-rotor coupling at quadratic order (clock speed untouched); Lie time part: the clock is"
  " slowed (subluminal) by O(r); no superluminal branch in either case [D, N]")

open('/home/claude/gkr/dossier_1236/V/v3_causality_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
