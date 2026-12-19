"""Q1 - constrained (Gauss) field versus minimized field: exact k-kernel of an activity modulation
at FIXED charge distribution.

Setting (v27, Etage II): x = 4 pi G X = v + lam q, q = 4 pi G P_c fixed by Gauss (independent of lam),
v = 4 pi G P_v transverse (n_vac = 0 in a bounded domain), minimized.
Energy (x 4 pi G, a0 = 1, kpc):  e = U_lam(|x|) + (kappa/2) lam |grad x|^2  (+ local terms of lam alone).

Analytic result to test (uniform background lam0, q0 along z, mode k at angle theta to q0, t = kappa lam0 k^2):
  2 * 4piG * E2 / |dlam|^2 = -q0^2 (1 - t)  -  q0^2 (1 - t)^2 sin^2(theta) / (m(theta) + t)
  m(theta) = m_par sin^2 + m_perp cos^2 ; first term = pointwise lam q (no vacuum response),
  second term = vacuum transverse response (Schur, <= 0), absent for k // q (planar / radial wall).
"""
import sys
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, '/home/claude/gkr/dossier_1245/V')
import lib1245 as L

out = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    out.append(s)


P('=' * 78)
P('v1_kernel : Q1, fixed charge, exact kernel of an activity modulation')
P('=' * 78)

# ---------------------------------------------------------------- A. identities
P('\nA. Identities of the common potential (finite differences, reduced units)')
for lam in (0.3, 0.5, 0.9, 1.0):
    for q in (0.01, 0.046, 0.3, 0.8):
        f = lambda l: L.Ulam(l * q, l)
        h = 1e-4
        fpp = (f(lam + h) - 2 * f(lam) + f(lam - h)) / h**2 if lam < 1 else (f(lam) - 2 * f(lam - h) + f(lam - 2 * h)) / h**2
        g = lambda l: L.Ulam_p(l * q, l)
        gp = (g(lam + h) - g(lam - h)) / (2 * h) if lam < 1 else (g(lam) - g(lam - h)) / h
        P(f'  lam={lam:4.2f} q={q:5.3f}  f\'\'/(-q^2) = {fpp/(-q**2):.5f}   g\'/(-q) = {gp/(-q):.5f}')
P('  => f(lam) = U_lam(lam q) has f\'\' = -q^2 exactly (concave), and g = U_lam\'(lam q) has g\' = -q exactly [D, N].')


# ---------------------------------------------------------------- B. closed-form kernel
def kernel_fixed_charge(lam, q, k, theta, kappa=L.KAPPA_KPC2, vacuum=True):
    t = kappa * lam * k**2
    base = -q**2 * (1 - t)
    if not vacuum:
        return base
    mpar, mperp = L.m_par(lam, q), L.m_perp(lam, q)
    mth = mpar * np.sin(theta)**2 + mperp * np.cos(theta)**2
    return base - q**2 * (1 - t)**2 * np.sin(theta)**2 / (mth + t)


def kernel_matrix(lam, q, k, theta, kappa=L.KAPPA_KPC2):
    """Same, by explicit Schur complement of the 3x3 form (dlam, v1, v2), built from first principles."""
    z = np.array([0, 0, 1.0])
    kh = np.array([np.sin(theta), 0, np.cos(theta)])
    e1 = np.array([np.cos(theta), 0, -np.sin(theta)])
    e2 = np.array([0, 1.0, 0])
    mpar, mperp = L.m_par(lam, q), L.m_perp(lam, q)
    M = mpar * np.outer(z, z) + mperp * (np.eye(3) - np.outer(z, z))
    t = kappa * lam * k**2
    # pieces of the energy: e_lamlam, e_lamx, e_xx at x0 = lam q z
    U1pp = L.U1pp(q)
    e_ll = q**2 * (U1pp + 1) / lam
    e_lx = -q * (U1pp + 1) / lam * z
    dx_l = q * z                         # dx = dlam q z + v
    Q = np.zeros((3, 3))
    Q[0, 0] = e_ll + 2 * e_lx @ dx_l + dx_l @ M @ dx_l + t * dx_l @ dx_l
    for i, e in enumerate((e1, e2), start=1):
        Q[0, i] = Q[i, 0] = e_lx @ e + dx_l @ M @ e + t * dx_l @ e
        for j, f in enumerate((e1, e2), start=1):
            Q[i, j] = e @ M @ f + t * (e @ f)
    S = Q[0, 0] - Q[0, 1:] @ np.linalg.solve(Q[1:, 1:], Q[1:, 0])
    return Q[0, 0], S


P('\nB. Closed form versus explicit Schur complement (3x3), kappa = 0.1 kpc^2')
P('   lam    q     k[1/kpc] theta  | pointwise(v=0)   closed form    Schur matrix   rel.err')
for lam, q, k, th in [(0.5, 0.046, 0.3, 0.0), (0.5, 0.046, 0.3, np.pi / 2), (0.5, 0.046, 3.0, np.pi / 3),
                      (0.9, 0.3, 1.0, 1.0), (0.2, 0.8, 10.0, 0.4), (1.0, 0.046, 0.01, np.pi / 2)]:
    cf = kernel_fixed_charge(lam, q, k, th)
    q00, S = kernel_matrix(lam, q, k, th)
    P(f'  {lam:4.2f} {q:6.3f} {k:8.2f} {th:5.2f}  | {q00: .6e}  {cf: .6e}  {S: .6e}  {abs(S-cf)/abs(cf):.1e}')

# degree-0 homogeneity without cohesion
P('\n   Without cohesion (kappa = 0): kernel / q^2 at lam=0.5, q=0.046, for |k| over 6 decades')
for th in (0.0, np.pi / 4, np.pi / 2):
    vals = [kernel_fixed_charge(0.5, 0.046, k, th, kappa=0.0) / 0.046**2 for k in (1e-3, 1e-1, 1e1, 1e3)]
    P(f'   theta={th:4.2f}: ' + '  '.join(f'{v:.6f}' for v in vals) + '   (independent of |k|: no length)')

# ---------------------------------------------------------------- C. real-space nonlinear minimization (2D)
P('\nC. Real-space check: 2D periodic box, nonlinear U_lam, minimize over transverse v = curl(psi)')


def spectral_ops(N, Lbox):
    kx = 2 * np.pi * np.fft.fftfreq(N, d=Lbox / N)
    KX, KY = np.meshgrid(kx, kx, indexing='ij')
    return KX, KY


def d(f, K):
    return np.real(np.fft.ifft2(1j * K * np.fft.fft2(f)))


def energy_and_grad(psi_flat, lam, q0, kappa, KX, KY, N):
    psi = psi_flat.reshape(N, N)
    v1 = d(psi, KY)
    v2 = -d(psi, KX)
    x1 = v1
    x2 = v2 + lam * q0                    # q0 along axis 2 ("z")
    p = np.sqrt(x1**2 + x2**2)
    U = L.Ulam(p, lam)
    gx = [d(x1, KX), d(x1, KY), d(x2, KX), d(x2, KY)]
    coh = 0.5 * kappa * lam * sum(gg**2 for gg in gx)
    E = np.mean(U + coh)
    dU = L.Ulam_p(p, lam) / np.where(p > 0, p, 1)
    F1 = dU * x1 - kappa * (d(lam * gx[0], KX) + d(lam * gx[1], KY))
    F2 = dU * x2 - kappa * (d(lam * gx[2], KX) + d(lam * gx[3], KY))
    # dE/dpsi = (-d_y F1 + d_x F2) / N^2 (mean)
    gpsi = (-d(F1, KY) + d(F2, KX)) / N**2
    return E, gpsi.ravel()


def run_case(lam0, q0, delta, kvec, kappa, N=32):
    kmag = np.hypot(*kvec)
    Lbox = 2 * np.pi / kmag * max(1, 1)
    # choose a box containing the mode exactly: use a box of size 2 pi / k along each nonzero direction
    nx = 1 if kvec[0] != 0 else 0
    ny = 1 if kvec[1] != 0 else 0
    Lb = 2 * np.pi / max(abs(kvec[0]), abs(kvec[1]))
    KX, KY = spectral_ops(N, Lb)
    xs = np.arange(N) * Lb / N
    X, Y = np.meshgrid(xs, xs, indexing='ij')
    kx = nx * 2 * np.pi / Lb * np.sign(kvec[0]) if nx else 0.0
    ky = ny * 2 * np.pi / Lb * np.sign(kvec[1]) if ny else 0.0
    lam = lam0 + delta * np.cos(kx * X + ky * Y)
    E0, _ = energy_and_grad(np.zeros(N * N), lam, q0, kappa, KX, KY, N)
    res = minimize(energy_and_grad, np.zeros(N * N), args=(lam, q0, kappa, KX, KY, N), jac=True,
                   method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-14, 'ftol': 1e-16})
    theta = np.arctan2(abs(kx), abs(ky))     # angle between k and q0 (axis 2)
    kk = np.hypot(kx, ky)
    pred_red = (kernel_fixed_charge(lam0, q0, kk, theta, kappa) - kernel_fixed_charge(lam0, q0, kk, theta, kappa, vacuum=False)) * delta**2 / 4
    return E0, res.fun, pred_red, theta, kk


P('   lam0   q0   delta  theta  k[1/kpc] kappa | E(v=0)-E_min(v)   predicted -reduction   ratio')
for (lam0, q0, delta, kvec, kappa) in [(0.5, 0.046, 0.02, (0.0, 1.0), 0.1), (0.5, 0.046, 0.02, (1.0, 0.0), 0.1),
                                        (0.5, 0.046, 0.02, (1.0, 1.0), 0.1), (0.5, 0.3, 0.02, (2.0, 0.0), 0.0),
                                        (0.7, 0.3, 0.05, (5.0, 5.0), 0.1), (0.5, 0.046, 0.2, (1.0, 0.0), 0.0)]:
    E0, Emin, pred, th, kk = run_case(lam0, q0, delta, kvec, kappa)
    ratio = (E0 - Emin) / (-pred) if pred != 0 else float('nan')
    P(f'  {lam0:4.2f} {q0:6.3f} {delta:5.2f} {th:5.2f} {kk:8.3f} {kappa:4.2f} | {E0-Emin: .6e}   {-pred: .6e}   {ratio:.4f}')
P('   (theta = 0: k // q, planar/radial wall: lam q is curl-free, v = 0 is optimal: no non-local term at all.)')
P('   E_min <= E(v=0) always (v = 0 admissible): the non-local part from the vacuum is <= 0 [D, N].')

# ---------------------------------------------------------------- D. gradient expansion and slaving
P('\nD. Gradient expansion at fixed theta: coefficient of t = kappa lam k^2 (in units of q^2)')
for lam, q in [(0.5, 0.046), (0.5, 0.3), (0.9, 0.046), (2 / 3, 0.9)]:
    row = []
    for th in (0.0, np.pi / 4, np.pi / 2):
        h = 1e-6
        k1 = np.sqrt(h / (L.KAPPA_KPC2 * lam))
        c = (kernel_fixed_charge(lam, q, k1, th) - kernel_fixed_charge(lam, q, 1e-12, th)) / h / q**2
        mpar, mperp = L.m_par(lam, q), L.m_perp(lam, q)
        mth = mpar * np.sin(th)**2 + mperp * np.cos(th)**2
        pred = 1 + np.sin(th)**2 * (2 * mth + 1) / mth**2
        row.append(f'th={th:4.2f}: {c:.5f} (pred {pred:.5f})')
    P(f'  lam={lam:4.2f} q={q:5.3f}  ' + ' | '.join(row))
P('  => k^2 coefficient >= kappa lam q^2 (bare cohesion on lam P_c) ; the vacuum adds a POSITIVE slaving part')
P('     sin^2(theta)(2m+1)/m^2 although its full kernel is negative: a locally-coupled minimized field with its')
P('     own stiffness gives a positive k^2 term (K_field (d field_eq/d lam)^2), bounded and here proportional to q^2.')

# ---------------------------------------------------------------- E. electrostatic analogue
P('\nE. Electrostatic analogue: D0 uniform, eps = eps0 + d_eps cos(k.r), min over transverse D of int D^2/(2 eps)')
P('   second order (per |d_eps|^2/2): pointwise part D0^2/eps0^3 (>0), non-local part -D0^2 sin^2(theta)/eps0^3 (<=0)')
for th in (0.0, np.pi / 4, np.pi / 2):
    D0, e0 = 1.0, 2.0
    loc = D0**2 / e0**3
    nl = -D0**2 * np.sin(th)**2 / e0**3
    P(f'   theta={th:4.2f}: pointwise {loc:.4f}  non-local {nl:.4f}  total {loc+nl:.4f} = D0^2 cos^2/eps0^3 = {D0**2*np.cos(th)**2/e0**3:.4f}')
P('   => same structure: the constrained piece is pointwise; the only non-local piece is the Schur reduction of')
P('      the minimized transverse part, homogeneous of degree 0 in k (no 1/k^2, no k^2, no length).')

# ---------------------------------------------------------------- F. lengths of the vacuum channel
P('\nF. Length of the vacuum channel l_v = sqrt(kappa lam / m(theta)) [kpc]')
for lam, q in [(1.0, 0.046), (0.5, 0.046), (0.5, 0.5), (0.1, 0.046)]:
    mp, mt = L.m_par(lam, q), L.m_perp(lam, q)
    P(f'   lam={lam:4.2f} q={q:5.3f}: m_par={mp:.3f} m_perp={mt:.3f}  l_v(par)={np.sqrt(0.1*lam/mp):.3f}  l_v(perp)={np.sqrt(0.1*lam/mt):.3f}')
P('   => at most sqrt(kappa) = 0.316 kpc ; ~ 1e-3 of l = 349 kpc.')

open('/home/claude/gkr/dossier_1245/V/v1_kernel_out.txt', 'w').write('\n'.join(out) + '\n')
