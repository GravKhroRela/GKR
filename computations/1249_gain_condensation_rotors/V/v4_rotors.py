"""1249 / V - Q4: can the rotors supply the gain ?

(a) Supercritical vacuum (more coupling than critical): condensation energy and spontaneous field, from the gap
    equation F_lam(y) = y^2/2 + lam Gt(y), Gt(y) = int_0^{1/3} 3 xi (xi - sqrt(xi^2+y^2)) dxi ; energy density
    = 72 a0^2 F/4piG (2B^2, B = 6 a0). Check of the v27 formula -|eps_G|^3 a0^2/6 ; |eps_G| needed for g = Pi0.
(b) Extra layers (any positive weight dN added to the layer measure): exact inequality
    gain(y) = int dN (sqrt(xi^2+y^2) - xi) dxi <= (y^2/2) int dN/xi = (y^2/2) Delta c, and Delta eps_G = -2 Delta c,
    i.e.  g <= |Delta eps_G| q^2/8piG. Numerical examples for the walls of 1249/v1.
(c) Six-rotor cell of the author (4096 states) in a field: H = J_c H_c + sum_i [ (y^2+2 Delta^2)/2 + Delta y G1_i + Delta^2 G4_i ],
    with G1, G4 two anticommuting generators of Cl_4 compatible with the singlet form J = tau_x (x) i sigma_y.
    For J_c = 0 the y^2 term vanishes (tangency: critical). Sign of the y^2 coefficient c2 for J_c > 0:
    c2 < 0 would be a gain (supercritical), c2 > 0 a cost (subcritical, Newton-like).
Run: python3 -I -B v4_rotors.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1249/V'); sys.path.append('/home/claude/gkr/dossier_1244/V')
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from lib1249 import PI0_A0
from libcell_sp import Space, Hpair

OUT = '/home/claude/gkr/dossier_1249/V/v4_rotors_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

def Gt(y): return y**3 - ((1 + 9 * y**2)**1.5 - 1) / 27
def F(y, lam): return y**2 / 2 + lam * Gt(y)

P('# 1249 V - Q4 ; Pi0 = %.4e a0^2/4piG' % PI0_A0)
# ---------------- (a) ----------------
P('\n## (a) supercritical vacuum: lam = 1 + delta (formal coupling above critical), eps_G = 2(1-lam)/lam')
P('   check Gt closed form vs gap integral: y=0.01: %.6e vs %.6e' % (Gt(0.01), quad(lambda x: 3 * x * (x - np.sqrt(x * x + 1e-4)), 0, 1 / 3)[0]))
P('    delta    eps_G     y0(num)   y0=(l^2-1)/6l   E_cond [Pi0]   |eps|^3/6 [Pi0]   q0/a0 = (l^2-1)/l')
for d in (0.01, 0.03, 0.05, 0.06, 0.07, 0.1):
    lam = 1 + d
    r = minimize_scalar(lambda y: F(y, lam), bounds=(0, 0.2), method='bounded', options=dict(xatol=1e-14))
    E = 72 * r.fun / PI0_A0
    eps = 2 * (1 - lam) / lam
    P('   %6.3f  %+7.4f   %.6f   %.6f        %8.3f        %8.3f          %.4f' % (d, eps, r.x, (lam**2 - 1) / (6 * lam), E, -abs(eps)**3 / 6 / PI0_A0, (lam**2 - 1) / lam))
for x in (0.5, 1.0, 1.6):
    e = (6 * x * PI0_A0)**(1 / 3)
    P('   condensation energy %.1f Pi0 needs |eps_G| = %.3f (spontaneous field ~ %.3f a0) ; SPARC 95%%: -0.06 < eps_G < 0.10 ; theory |eps_G| < 1.3e-4' % (x, e, e))

# ---------------- (b) ----------------
P('\n## (b) extra layers: gain <= (y^2/2) Delta c  <=>  g <= |Delta eps_G| q^2/8piG  (y = q/6a0 at small field)')
for qw in (0.03, 0.007, 0.003, 0.0013, 0.00013):
    yw = qw / 6
    target = 1.0 * PI0_A0 / 72            # gain of 1 Pi0 in F units
    for xi0_rel in (0.3, 1.0, 3.0):
        xi0 = xi0_rel * yw
        w0 = target / (np.sqrt(xi0**2 + yw**2) - xi0)
        dc = w0 / xi0
        bound = (yw**2 / 2) * dc
        natural = 1.5 * (2 * yw)**2             # int_0^{2 y_w} N dxi
        P('   q_w = %.5f a0, layer at xi0 = %.1f y_w: weight %.2e (natural weight below 2y_w: %.2e, x%.0f) ; Delta c = %.3g -> Delta eps_G = %.3g ; gain/bound = %.3f'
          % (qw, xi0_rel, w0, natural, w0 / natural, dc, -2 * dc, target / bound))
P('   -> to give 1 Pi0 at the MW wall field (0.003-0.007 a0) the extra layers shift the zero-field stiffness by |Delta eps_G| ~ 4-60 ;')
P('      a field-activated version keeps eps_G(0) but has the same slope eps_eff between q = 0 and q_w (Q1-F).')

# ---------------- (c) ----------------
P('\n## (c) six-rotor cell of the author in a field (4096 states)')
tx = np.array([[0, 1], [1, 0]], complex); ty = np.array([[0, -1j], [1j, 0]]); tz = np.diag([1., -1.]).astype(complex); I2 = np.eye(2)
J = np.kron(tx, 1j * ty).real
paulis = {'I': I2, 'x': tx, 'y': ty, 'z': tz}
gam = []
for a in 'Ixyz':
    for b in 'Ixyz':
        if a == 'I' and b == 'I':
            continue
        M = np.kron(paulis[a], paulis[b])
        if np.allclose(J @ M @ np.linalg.inv(J), M.T):
            gam.append((a + b, M))
P('   Pauli strings with J M J^-1 = M^T (vector of Sp(4) = Spin(5)): %s' % [g[0] for g in gam])
ok = all(np.allclose(g1[1] @ g2[1] + g2[1] @ g1[1], 0) for i, g1 in enumerate(gam) for g2 in gam[i + 1:])
P('   pairwise anticommuting: %s (%d matrices)' % (ok, len(gam)))
G1, G4 = gam[0][1], gam[1][1]
# check: single rotor ground energy = (sqrt(y^2+D^2)-D)^2/2
for y in (0.0, 0.3, 1.0):
    Hr = 0.5 * (y**2 + 2) * np.eye(4) + y * G1 + G4
    P('   single rotor (Delta = 1), y = %.1f : E0 = %.6f, (sqrt(y^2+1)-1)^2/2 = %.6f' % (y, np.linalg.eigvalsh(Hr)[0], 0.5 * (np.sqrt(y * y + 1) - 1)**2))
S = Space(6)
Hc = Hpair(S, (0, 1, 2), (3, 4, 5))
Iloc = sp.identity(4, format='csr')
def site_op(op, i):
    mats = [Iloc] * 6; mats[i] = sp.csr_matrix(op)
    M = mats[0]
    for m in mats[1:]:
        M = sp.kron(M, m, format='csr')
    return M
SG1 = sum(site_op(G1, i) for i in range(6)).tocsr()
SG4 = sum(site_op(G4, i) for i in range(6)).tocsr()
P('   [H_c, sum G1] norm = %.2e (G1 is a vector, not invariant: expected nonzero)' % sp.linalg.norm(Hc @ SG1 - SG1 @ Hc))
def E0(Jc, y, Dl=1.0):
    H = Jc * Hc + Dl * y * SG1 + Dl**2 * SG4 + 6 * 0.5 * (y**2 + 2 * Dl**2) * sp.identity(S.dim, format='csr')
    return eigsh(H.astype(complex) if np.iscomplexobj(G1) else H, k=1, which='SA', tol=1e-12)[0][0].real
P('   J_c/Delta^2   E0(0)/6     c2 = [E0(y)-E0(0)]/(6 y^2) at y = 0.02, 0.05 (free rotors: 0 ; blocked: +1/2)')
allc = []
for Jc in (0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0):
    e0 = E0(Jc, 0.0)
    c = [(E0(Jc, y) - e0) / (6 * y * y) for y in (0.02, 0.05)]
    allc += c
    P('   %8.2f     %+.6f   %+.5f  %+.5f' % (Jc, e0 / 6, c[0], c[1]))
P('   min c2 over the scan = %+.5f (negative would mean a gain in field, i.e. eps_G < 0)' % min(allc))

open(OUT, 'w').write('\n'.join(out) + '\n')
