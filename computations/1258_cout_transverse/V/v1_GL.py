"""V1258 - Q1/Q3: anisotropy of the AMPLITUDE gradient for GL energies (numerical, exact algebra).
f = K1 d_i A_aj d_i A*_aj + K2 d_i A_ai d_j A*_aj + K3 d_i A_aj d_j A*_ai  (weak coupling K1=K2=K3=K)
For A_ai(x) = u(x) e_ai with fixed structure e: f = g_i g_j M_ij, M = K1 tr(e e^+) delta + K2 (..) + K3 (..).
Stiffness along unit vector k: k.M.k. Report k_perp = (stiffness perp to axis)/(stiffness along axis) - 1."""
import numpy as np
rng = np.random.default_rng(1)
def M_of(e, K=(1., 1., 1.)):
    K1, K2, K3 = K
    M = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            g = np.zeros(3); g[i] += 1; gg = np.zeros(3); gg[j] += 1
            # bilinear form: f(g) = sum ... evaluated by polarisation
    def f(g):
        dA = g[:, None, None] * e[None, :, :]          # dA[k, a, i] = g_k e_ai
        t1 = np.sum(np.abs(dA)**2)
        v = np.einsum('iai->a', dA)                    # d_i A_ai
        t2 = np.sum(np.abs(v)**2)
        t3 = np.real(np.einsum('iaj,jai->', dA, dA.conj()))
        return K1 * t1 + K2 * t2 + K3 * t3
    for i in range(3):
        for j in range(3):
            a = np.eye(3)[i]; b = np.eye(3)[j]
            M[i, j] = 0.25 * (f(a + b) - f(a - b))
    return M
z = np.array([0, 0, 1.]); x = np.array([1., 0, 0]); y = np.array([0, 1., 0])
d = z
cases = {
    'A (axial, l=z)': np.outer(d, x + 1j * y) / np.sqrt(2),
    'B (R=I)': np.eye(3) / np.sqrt(3),
    'polaire (n=z)': np.outer(d, z),
    'planaire 2D (orbital x,y)': (np.outer(x, x) + np.outer(y, y)) / np.sqrt(2),
}
for K in ((1, 1, 1), (1, 1.1, 1.1), (1, 0.9, 0.9)):
    print(f'K1,K2,K3 = {K}')
    for name, e in cases.items():
        M = M_of(e, K)
        par, per = M[2, 2], M[0, 0]
        print(f'   {name:28s}: M_zz={par:.4f} M_xx={per:.4f} -> k_perp(axe z) = {per/par-1:+.4f}  (offdiag max {np.max(np.abs(M-np.diag(np.diag(M)))):.1e})')
# general formula for A: k_perp = (K2+K3)/(2K1) ; polar (axis z): (K1)/(K1+K2+K3) - 1
for K in ((1, 1, 1), (1, 1.1, 1.1)):
    K1, K2, K3 = K
    print(f'check A: (K2+K3)/(2K1) = {(K2+K3)/(2*K1):.4f} ; polaire: K1/(K1+K2+K3)-1 = {K1/(K1+K2+K3)-1:+.4f}')
# Landau-de Gennes uniaxial Q = S (nn - I/3): f = L1 |dQ|^2 + L2 (d_j Q_ij)^2 -> amplitude S gradient
def ldg(L1, L2):
    n = z; Q0 = np.outer(n, n) - np.eye(3) / 3
    def f(g):
        dQ = g[:, None, None] * Q0[None]
        return L1 * np.sum(dQ**2) + L2 * np.sum(np.einsum('jij->i', dQ)**2)
    par = f(z); per = f(x)
    return per / par - 1
for L2 in (+1.0, +0.5, -0.5, -1.0):
    print(f'LdG uniaxial, L1=1, L2={L2:+.1f}: k_perp (axe de symetrie = q) = {ldg(1, L2):+.4f}  [formule -3L2/(6L1+4L2) = {-3*L2/(6+4*L2):+.4f}]')
# director l=1 tilt: second-order Frank density check  <|grad n|^2>_2 = (2/3) beta'^2 (no beta^2 term)
def frank_avg(beta, dbeta, r, eps=1e-4, h=1e-5, nq=40):
    c, wc = np.polynomial.legendre.leggauss(nq); ph = np.linspace(0, 2*np.pi, 2*nq, endpoint=False)
    def nfield(X):
        R = np.linalg.norm(X); er = X / R
        T = np.array([0, 0, 1.]) - X[2] / R * er
        nn = er + eps * beta(R) * T
        return nn / np.linalg.norm(nn)
    tot = 0.0; tot0 = 0.0
    for ci, wi in zip(c, wc):
        s = np.sqrt(1 - ci**2)
        for p in ph:
            X = r * np.array([s*np.cos(p), s*np.sin(p), ci])
            G = np.zeros((3, 3))
            for k in range(3):
                dx = np.zeros(3); dx[k] = h
                G[k] = (nfield(X + dx) - nfield(X - dx)) / (2*h)
            tot += wi * np.sum(G**2) / (2*len(ph))
    return tot
for (beta, dbeta, lab) in ((lambda r: r**2, lambda r: 2*r, 'beta=r^2'), (lambda r: 1.0 + 0*r, lambda r: 0*r, 'beta=1'), (lambda r: np.sin(r), np.cos, 'beta=sin r')):
    r = 0.7
    a = frank_avg(beta, dbeta, r)
    pred = 2 / r**2 + 1e-8 * (2/3) * dbeta(r)**2
    print(f'Frank l=1 {lab:10s}: <|grad n|^2> - 2/r^2 = {(a-2/r**2)/1e-8:+.5f} x eps^2 ; predit (2/3) beta\'^2 = {(2/3)*dbeta(r)**2:+.5f}')
