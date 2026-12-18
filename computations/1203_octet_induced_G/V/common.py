"""Common tools for the 1203 verification (V).

Octet lattice Hamiltonian h(p) = M G0 + b sum_j sin(p_j) G_j, units d = hbar c = 1, b = 1.
Real-space hopping along j: psi^dag_{x+j} (i b/2 G_j) psi_x + h.c.
Geometry couplings (lapse N = 1+phi, spatial scale a = 1-psi):
  mass term weight          N(x)
  link weight (fn of mean)  (1+phibar)/(1-psibar)          'mean'
  link weight (mean of fn)  [f(x)+f(x+j)]/2                 'avgf'
Prescription (A) = psi = 0 ; prescription (B) = psi = phi.
"""
import numpy as np

s0 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
G0 = np.kron(sz, s0)
G1 = np.kron(sx, sx)
G2 = np.kron(sx, sy)
G3 = np.kron(sx, sz)
GAM = [G0, G1, G2, G3]


def check_clifford():
    err = 0.0
    for a in range(4):
        for c in range(4):
            ac = GAM[a] @ GAM[c] + GAM[c] @ GAM[a]
            err = max(err, np.abs(ac - 2 * (a == c) * np.eye(4)).max())
        err = max(err, np.abs(GAM[a] - GAM[a].conj().T).max())
    return err


def link_weight(phi1, psi1, phi2, psi2, scheme):
    if scheme == 'mean':
        pb = 0.5 * (phi1 + phi2)
        qb = 0.5 * (psi1 + psi2)
        return (1 + pb) / (1 - qb)
    elif scheme == 'avgf':
        return 0.5 * ((1 + phi1) / (1 - psi1) + (1 + phi2) / (1 - psi2))
    raise ValueError(scheme)


def chain_hamiltonian(phi, psi, py, pz, M, b=1.0, scheme='mean'):
    """4L x 4L Hamiltonian of the x-chain at fixed transverse momenta (py, pz)."""
    L = len(phi)
    H = np.zeros((4 * L, 4 * L), dtype=complex)
    A = 0.5j * b * G1
    for x in range(L):
        N = 1 + phi[x]
        ftr = (1 + phi[x]) / (1 - psi[x])  # transverse links join equal-x sites
        onsite = N * M * G0 + ftr * b * (np.sin(py) * G2 + np.sin(pz) * G3)
        H[4 * x:4 * x + 4, 4 * x:4 * x + 4] += onsite
        y = (x + 1) % L
        w = link_weight(phi[x], psi[x], phi[y], psi[y], scheme)
        H[4 * y:4 * y + 4, 4 * x:4 * x + 4] += w * A
        H[4 * x:4 * x + 4, 4 * y:4 * y + 4] += w * A.conj().T
    return H


def vacuum_energy_chain(phi, psi, M, Lt, b=1.0, scheme='mean'):
    """Sum of negative eigenvalues over all (py,pz) on an Lt x Lt transverse grid."""
    ps = 2 * np.pi * np.arange(Lt) / Lt
    E = 0.0
    for py in ps:
        for pz in ps:
            ev = np.linalg.eigvalsh(chain_hamiltonian(phi, psi, py, pz, M, b, scheme))
            E += ev[ev < 0].sum()
    return E


# ---------------- Lindhard (second order) formulas ----------------

def second_order_density(M, k, ex_phi, ex_psi, px, sy2sz2_list, wts, b=1.0, scheme='mean'):
    """Second-order vacuum energy per site per unit (amplitude^2) for
    phi = ex_phi * cos(k x), psi = ex_psi * cos(k x) (only the coefficient of eps^2).

    px: array of p_x samples (uniform periodic grid, weight 1/len), sy2sz2_list: values of
    s = sin^2 py + sin^2 pz on the transverse sample set with weights wts (sum to 1).
    Returns (pert, seagull, t_link) where total = pert + seagull.
    """
    px = np.asarray(px)[:, None]
    s = np.asarray(sy2sz2_list)[None, :]
    w = np.asarray(wts)[None, :] / px.shape[0]
    d0 = M
    dx = b * np.sin(px)
    dxp = b * np.sin(px + k)
    dt2 = b * b * s
    E = np.sqrt(d0 ** 2 + dx ** 2 + dt2)
    Ep = np.sqrt(d0 ** 2 + dxp ** 2 + dt2)
    # vertex: mass part ex_phi*M ; hop part (ex_phi+ex_psi) * b cos(k/2) sin(px+k/2) along x,
    # transverse (ex_phi+ex_psi) * d_t  (transverse links: same-x sites, weight N(x)/a(x))
    ch = ex_phi + ex_psi
    v0 = ex_phi * M
    vx = ch * b * np.cos(k / 2) * np.sin(px + k / 2)
    # v.v, dhat.v, dhat'.v with transverse v_t = ch * d_t
    vv = v0 ** 2 + vx ** 2 + ch ** 2 * dt2
    dv = (d0 * v0 + dx * vx + ch * dt2) / E
    dpv = (d0 * v0 + dxp * vx + ch * dt2) / Ep
    dd = (d0 * d0 + dx * dxp + dt2) / (E * Ep)
    F = vv * (1 + dd) - 2 * dv * dpv
    pert = -0.5 * np.sum(w * F / (E + Ep))
    # link expectation per link (direction x; equal for y, z by cubic symmetry): -2 <d_x^2/E>
    t_link = -2.0 * np.sum(w * dx ** 2 / E)
    # second-order link weight coefficient: f = 1 + phibar + psibar + phibar psibar + psibar^2
    q2 = ex_phi * ex_psi + ex_psi ** 2
    if scheme == 'mean':
        geo = 0.5 * (np.cos(k / 2) ** 2 + 2.0)
    else:
        geo = 0.5 * 3.0
    seagull = t_link * q2 * geo
    return pert, seagull, t_link


def transverse_quarter_grid(Nt, b=1.0):
    """Midpoint grid on (0, pi/2)^2 for (py, pz); exact reduction of the full periodic
    grid with 4*Nt points per direction (offset by half a step)."""
    p = (np.arange(Nt) + 0.5) * (np.pi / 2) / Nt
    S = (np.sin(p)[:, None] ** 2 + np.sin(p)[None, :] ** 2).ravel()
    W = np.full(S.size, 1.0 / S.size)
    return S, W


def transverse_full_grid(Lt):
    p = 2 * np.pi * np.arange(Lt) / Lt
    S = (np.sin(p)[:, None] ** 2 + np.sin(p)[None, :] ** 2).ravel()
    W = np.full(S.size, 1.0 / S.size)
    return S, W


def vacuum_energy_per_site(M, px, S, W, b=1.0):
    px = np.asarray(px)[:, None]
    E = np.sqrt(M ** 2 + b * b * np.sin(px) ** 2 + b * b * S[None, :])
    return -2.0 * np.sum(W[None, :] * E) / px.shape[0]
