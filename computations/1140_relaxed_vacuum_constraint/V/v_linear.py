"""Check of the linear response with a soft vacuum (dossier 1140, V).

Local (WKB) model: homogeneous cold charge at rest at the law, density rho0,
background phantom field p along z. Field units: rhat = 4 pi G rho0.
Hessian of U(|X|): H = I + Vmat, Vmat = nu_par zz + nu_perp (I - zz).
Unknowns per Fourier mode k (longitudinal): charge displacement xi (3 comps),
vacuum longitudinal charge dN, vacuum transverse polarisation T (2 comps).
We solve the full vector problem numerically and compare with the closed form
omega^2 = rhat * nu_k * eps, eps = (k l)^2 / (nu_k + (k l)^2).
"""
import numpy as np

def solve_mode(kvec, rhat, nu_par, nu_perp, ell, transverse_vacuum=True):
    k = np.linalg.norm(kvec); kh = kvec / k
    zz = np.outer([0, 0, 1], [0, 0, 1])
    V = nu_par * zz + nu_perp * (np.eye(3) - zz)
    # basis transverse to k
    a = np.array([1.0, 0, 0]) if abs(kh[0]) < 0.9 else np.array([0, 1.0, 0])
    t1 = np.cross(kh, a); t1 /= np.linalg.norm(t1); t2 = np.cross(kh, t1)
    # total phantom perturbation dx = kh*(i a_tot/k) + T ; with a_tot = s + dN
    # vacuum eq: V dx + l^2 (i k) dN = dg_ext ; charge eq: xi'' = dg_ext - V dx
    # Static-elimination: express V dx along kh as nu_eff*(i a/k)
    if transverse_vacuum:
        Vinv = np.linalg.inv(V)
        nu_eff = 1.0 / (kh @ Vinv @ kh)
    else:
        nu_eff = kh @ V @ kh
    # longitudinal algebra -> s'' = -rhat*eps*(nu_eff s + k^2 dPhi)
    eps = (k * ell) ** 2 / (nu_eff + (k * ell) ** 2)
    return nu_eff, eps, rhat * nu_eff * eps

def brute_force(kvec, rhat, nu_par, nu_perp, ell):
    """Generalised eigenproblem on (xi, dN, T) without any closed form."""
    k = np.linalg.norm(kvec); kh = kvec / k
    zz = np.outer([0, 0, 1], [0, 0, 1])
    V = nu_par * zz + nu_perp * (np.eye(3) - zz)
    a = np.array([1.0, 0, 0]) if abs(kh[0]) < 0.9 else np.array([0, 1.0, 0])
    t1 = np.cross(kh, a); t1 /= np.linalg.norm(t1); t2 = np.cross(kh, t1)
    # real formulation: s = -i k rhat (kh.xi)/... use variables:
    # charge density field s = rhat*k*(kh.xi) up to a factor i (absorbed);
    # dx = kh*(s+dN)/k + T1 t1 + T2 t2 (phases absorbed consistently)
    # vacuum eq (3 comps): V dx + l^2 k dN kh = 0 (free oscillation, no drive)
    # unknowns given s: dN, T1, T2 -> linear solve
    def vac_solve(s):
        # V(kh*(s+dN)/k + T1 t1 + T2 t2) + l^2 k dN kh = 0
        A = np.column_stack([V @ kh / k + ell**2 * k * kh, V @ t1, V @ t2])
        b = -V @ kh * s / k
        return np.linalg.solve(A, b)
    # charge eq projected: xi'' . kh = -(V dx).kh  -> s'' = -rhat*k*(V dx).kh
    sol = vac_solve(1.0)
    dN, T1, T2 = sol
    dx = kh * (1.0 + dN) / k + T1 * t1 + T2 * t2
    omega2 = rhat * k * (kh @ (V @ dx))
    # transverse charge components feel (V dx)_perp: check it vanishes
    perp = np.linalg.norm((V @ dx) - kh * (kh @ (V @ dx)))
    return omega2, perp

rng = np.random.default_rng(1)
maxerr = 0.0; maxperp = 0.0
for _ in range(20000):
    kvec = rng.normal(size=3) * 10 ** rng.uniform(-1.5, 1.5)
    nu_par = 10 ** rng.uniform(-1.5, 1.5); nu_perp = 10 ** rng.uniform(-1.5, 1.0)
    ell = 10 ** rng.uniform(-1.5, 1.5); rhat = 1.0
    _, eps, w2 = solve_mode(kvec, rhat, nu_par, nu_perp, ell)
    w2b, perp = brute_force(kvec, rhat, nu_par, nu_perp, ell)
    maxerr = max(maxerr, abs(w2 - w2b) / w2b); maxperp = max(maxperp, perp)
print("closed form vs brute force: max rel err omega^2 = %.2e, max transverse residual = %.2e" % (maxerr, maxperp))

# limits
for ell in [1e3, 1.0, 1e-3]:
    _, eps, w2 = solve_mode(np.array([0.3, 0, 0.4]), 1.0, 7.4, 1.9, ell)
    print("ell=%g: eps=%.4f omega^2/rhat=%.4f" % (ell, eps, w2))

# driven static response: s_static = -k^2 dPhi / nu (independent of ell), dN_static = 0
nu, k, ell, dPhi = 2.0, 0.5, 0.7, 1.0
eps = (k * ell) ** 2 / (nu + (k * ell) ** 2)
s_st = -k**2 * dPhi / nu
dN_st = -(k**2 * dPhi + nu * s_st) / (nu + (k * ell) ** 2)
print("static: s=%.4f dN=%.2e  (v26: s=%.4f)" % (s_st, dN_st, -k**2 * dPhi / nu))
