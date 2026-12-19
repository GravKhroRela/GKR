"""1238 / V - Q1: Spin(4) inside Spin(5) in the four-state rotor; chirality; what blocking does to the chiral sectors.
All checks are exact linear algebra (numpy eigh), random tests over many (y, Delta)."""
import sys
sys.dont_write_bytecode = True
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib1238 import G, I4, I2, PAULI, Sig, JLR, casimir, comm, bloch, rand_unit

np.set_printoptions(precision=4, suppress=True)
rng = np.random.default_rng(1238)
out = []
P = lambda *a: out.append(" ".join(str(x) for x in a))

# ---------------------------------------------------------------- (a) Clifford, Spin(5), chirality
err = max(np.abs(G[a] @ G[b] + G[b] @ G[a] - 2 * (a == b) * I4).max() for a in range(5) for b in range(5))
P(f"(a) Cl5 check: max error {err:.1e}")
prod5 = G[0] @ G[1] @ G[2] @ G[3] @ G[4]
P(f"    G1 G2 G3 G4 G5 = {np.round(prod5[0,0],6)} x I  (deviation {np.abs(prod5 - prod5[0,0]*I4).max():.1e})")
chi5 = -(G[0] @ G[1] @ G[2] @ G[3])          # chirality := Gamma_5 = -G1G2G3G4 (sign fixed so that J_L lives on +1)
P(f"    chirality -G1G2G3G4: hermitian err {np.abs(chi5 - chi5.conj().T).max():.1e}, square-1 err {np.abs(chi5@chi5 - I4).max():.1e},"
  f" equals {'+' if np.allclose(chi5, G[4]) else '-' if np.allclose(chi5, -G[4]) else '?'}G5")
S10 = [Sig(a, b) for a in range(5) for b in range(a + 1, 5)]
C5 = casimir(S10)
P(f"    Spin(5) Casimir on the 4 = {np.round(C5[0,0].real,6)} x I (so(5) spinor: 5/2)  dev {np.abs(C5 - C5[0,0]*I4).max():.1e}")

# ---------------------------------------------------------------- (b) Spin(4)_(5) = SU(2)_L x SU(2)_R
JL, JR = JLR((0, 1, 2, 3))
e_alg = 0.0
for i in range(3):
    j, k = (i + 1) % 3, (i + 2) % 3
    e_alg = max(e_alg, np.abs(comm(JL[i], JL[j]) - 1j * JL[k]).max(), np.abs(comm(JR[i], JR[j]) - 1j * JR[k]).max())
e_LR = max(np.abs(comm(a, b)).max() for a in JL for b in JR)
e_chi = max(np.abs(comm(a, chi5)).max() for a in JL + JR)
PL, PR = 0.5 * (I4 + chi5), 0.5 * (I4 - chi5)
cL, cR = casimir(JL), casimir(JR)
P(f"(b) su(2)_L, su(2)_R algebra err {e_alg:.1e}; [J_L, J_R] = 0 err {e_LR:.1e}; [J, chirality] = 0 err {e_chi:.1e}")
P(f"    J_L^2 = 3/4 P(chi=+1) err {np.abs(cL - 0.75*PL).max():.1e} ;  J_R^2 = 3/4 P(chi=-1) err {np.abs(cR - 0.75*PR).max():.1e}")
P("    => 4 = (2,1) [chirality +1] + (1,2) [chirality -1]")

# chiral basis adapted to Gamma_4: L basis = chi=+1 eigenvectors, R basis = Gamma_4 * (L basis)
w, U = np.linalg.eigh(chi5)
Lb = U[:, w > 0]
Rb = G[3] @ Lb
B = np.hstack([Lb, Rb])
Gc = [B.conj().T @ g @ B for g in G]
P(f"    in the chiral basis, Gamma_4 = [[0,1],[1,0]] err {np.abs(Gc[3] - np.block([[0*I2, I2], [I2, 0*I2]])).max():.1e};"
  f" chirality = diag(1,1,-1,-1) err {np.abs(B.conj().T @ chi5 @ B - np.diag([1,1,-1,-1])).max():.1e}")
# tau_i = i <L| G4 G_i |L>  (su(2) triple on L); A = <R|M|L> = D - i y.tau  (quaternion)
tau = [1j * (Lb.conj().T @ G[3] @ G[i] @ Lb) for i in range(3)]
e_tau = max(np.abs(tau[i] @ tau[(i+1) % 3] - 1j * tau[(i+2) % 3]).max() for i in range(3))
P(f"    tau_i = i<L|G4 G_i|L> is a right-handed Pauli triple: err {e_tau:.1e}")
worstA = 0.0
for _ in range(200):
    y = rng.normal(size=3); D = rng.uniform(0.01, 1/3)
    M = sum(y[i] * Gc[i] for i in range(3)) + D * Gc[3]
    A = M[2:, :2]
    Aq = D * I2 - 1j * sum(y[i] * tau[i] for i in range(3))
    worstA = max(worstA, np.abs(M[:2, :2]).max(), np.abs(M[2:, 2:]).max(), np.abs(A - Aq).max(),
                 np.abs(A.conj().T @ A - (D**2 + y @ y) * I2).max())
P(f"    M = S.Gamma is chirality-odd, M = [[0, A^+],[A, 0]], A = Delta - i y.tau (quaternion), A^+A = |S|^2: max err {worstA:.1e}")
P("    => the rotor S=(d,z) in R^4 is the quaternion z - i d.tau ; S^3(Delta) = Delta.SU(2); L x R act by q -> gL q gR^+")

# ---------------------------------------------------------------- (c) blocking vs chirality
Pm = 0.5 * (I4 - G[3])
e_blk = np.abs(Pm @ chi5 @ Pm).max()
P(f"(c) blocked subspace Gamma_4=-1: P_- chi P_- = 0 err {e_blk:.1e}  -> every blocked state has <chirality> = 0 (half L, half R)")
P(f"    Gamma_4 anticommutes with chirality: err {np.abs(G[3]@chi5 + chi5@G[3]).max():.1e}  -> Gamma_4 swaps the two sectors")
# stabiliser of the blocking axis in Spin(4)_(5): diagonal SU(2)_D = J_L + J_R
JD = [a + b for a, b in zip(JL, JR)]
P(f"    [J_L+J_R, Gamma_4] err {max(np.abs(comm(j, G[3])).max() for j in JD):.1e} ;"
  f" [J_L, Gamma_4] size {max(np.abs(comm(j, G[3])).max() for j in JL):.2f} ; [J_R, Gamma_4] size {max(np.abs(comm(j, G[3])).max() for j in JR):.2f}")
P("    => blocking axis e4 is fixed only by the diagonal SU(2)_D (ordinary rotations of d); not a chiral sector, not L nor R")

# free ground space: <chirality> = 0, chirality maps ground <-> excited, L-R twist = 2 chi
worst = dict(chi=0, swap=0, twist_par=0, twist_ang=0, v2=0, blk=0)
for _ in range(300):
    y = rng.normal(size=3) * rng.uniform(0, 2); D = rng.uniform(0.01, 1/3)
    yy = np.linalg.norm(y); yh = y / yy; E = np.sqrt(D**2 + yy**2)
    H = 0.5 * (yy**2 + 2 * D**2) * I4 + D * (sum(y[i] * G[i] for i in range(3)) + D * G[3])
    ev, V = np.linalg.eigh(H)
    Pg = V[:, :2] @ V[:, :2].conj().T
    Pe = V[:, 2:] @ V[:, 2:].conj().T
    worst['chi'] = max(worst['chi'], np.abs(Pg @ chi5 @ Pg).max())
    worst['swap'] = max(worst['swap'], np.abs(chi5 @ Pg @ chi5 - Pe).max())
    # twist: random state in the ground doublet -> chiral components in tau frame
    c = rng.normal(size=2) + 1j * rng.normal(size=2)
    psi = V[:, :2] @ c
    pc = B.conj().T @ psi
    psiL, psiR = pc[:2], pc[2:]
    n = np.array([np.vdot(psiL, t @ psiL).real for t in tau]) / np.vdot(psiL, psiL).real
    m = np.array([np.vdot(psiR, t @ psiR).real for t in tau]) / np.vdot(psiR, psiR).real
    chi = np.arctan2(yy, D)
    worst['twist_par'] = max(worst['twist_par'], abs(n @ yh - m @ yh))
    nperp, mperp = n - (n @ yh) * yh, m - (m @ yh) * yh
    if np.linalg.norm(nperp) > 1e-3:
        ang = np.arccos(np.clip(nperp @ mperp / np.linalg.norm(nperp) / np.linalg.norm(mperp), -1, 1))
        worst['twist_ang'] = max(worst['twist_ang'], abs(ang - 2 * chi) if 2 * chi <= np.pi else abs(ang - (2 * np.pi - 2 * chi)))
    worst['v2'] = max(worst['v2'], abs(np.vdot(psi, 0.5 * (I4 + G[3]) @ psi).real / np.vdot(psi, psi).real - 0.5 * (1 - D / E)))
    # blocked state (Gamma_4=-1): n = m
    phi = Pm @ (rng.normal(size=4) + 1j * rng.normal(size=4)); pc = B.conj().T @ phi
    nb = np.array([np.vdot(pc[:2], t @ pc[:2]).real for t in tau]) / np.vdot(pc[:2], pc[:2]).real
    mb = np.array([np.vdot(pc[2:], t @ pc[2:]).real for t in tau]) / np.vdot(pc[2:], pc[2:]).real
    worst['blk'] = max(worst['blk'], np.abs(nb - mb).max())
P("    over 300 random (y, Delta):")
P(f"    free ground doublet: P_g chi P_g = 0                                  max err {worst['chi']:.1e}")
P(f"    chirality maps ground doublet onto excited doublet (chi P_g chi = P_e)  max err {worst['swap']:.1e}")
P(f"    blocked state: L and R Bloch vectors equal (n = m, 'locked')            max err {worst['blk']:.1e}")
P(f"    free ground state: n.yhat = m.yhat                                     max err {worst['twist_par']:.1e}")
P(f"    free ground state: n is m rotated about yhat by 2 chi, tan chi = y/Delta max err {worst['twist_ang']:.1e}")
P(f"    weight on Gamma_4=+1 = v^2 = (1 - Delta/E)/2                           max err {worst['v2']:.1e}")
P("    => free and blocked are not two chiralities: both are chirality-neutral; blocking LOCKS the R half to the L half,")
P("       the field TWISTS one against the other by 2 chi (the polarisation). At y = 0 the twist vanishes: same state.")

# ---------------------------------------------------------------- (d) other Spin(4)'s: Stab(e_a) has chirality ~ Gamma_a
P("(d) Stab(e_a) in Spin(5): chirality = product of the four other gammas")
for a in range(5):
    others = [b for b in range(5) if b != a]
    pr = G[others[0]] @ G[others[1]] @ G[others[2]] @ G[others[3]]
    s = np.vdot(G[a].ravel(), pr.ravel()).real / 4
    P(f"    a={a+1}: product = {s:+.0f} x Gamma_{a+1} (err {np.abs(pr - s*G[a]).max():.1e})")
JL4, JR4 = JLR((0, 1, 2, 4))     # Spin(4) rotating axes 1,2,3,5 = Stab(e4)
c4L, c4R = casimir(JL4), casimir(JR4)
Pp = 0.5 * (I4 + G[3])
P(f"    Stab(e4): J'^2 Casimirs on Gamma_4=-1 (blocked): {np.round(np.trace(Pm@c4L@Pm).real/2,4)}, {np.round(np.trace(Pm@c4R@Pm).real/2,4)} ;"
  f" on Gamma_4=+1: {np.round(np.trace(Pp@c4L@Pp).real/2,4)}, {np.round(np.trace(Pp@c4R@Pp).real/2,4)}")
P("    => for the Spin(4) that fixes the blocking axis, 'blocked' IS one chiral sector (Gamma_4 = -1); the other sector")
P("       (Gamma_4=+1, z = -Delta, 'anti-home') costs 2 Delta^2 more: the two chiralities are split by the home term.")
P("       The field y.Gamma flips this chirality: the free ground state carries weight v^2 on the other sector.")
# stabiliser of the rotor's own direction S-hat: its chirality is ~ M, ground doublet = one chiral sector
worst2 = 0.0
for _ in range(100):
    y = rng.normal(size=3); D = rng.uniform(0.01, 1/3)
    S5 = np.r_[y, D, 0.0]; Sh = S5 / np.linalg.norm(S5)
    Q, _ = np.linalg.qr(np.c_[Sh, rng.normal(size=(5, 4))])
    f = Q[:, 1:5]
    Gp = [sum(f[a, k] * G[a] for a in range(5)) for k in range(4)]
    JLp, JRp = JLR((0, 1, 2, 3), Gp)
    H = 0.5 * (y @ y + 2 * D**2) * I4 + D * (sum(y[i] * G[i] for i in range(3)) + D * G[3])
    ev, V = np.linalg.eigh(H); Pg = V[:, :2] @ V[:, :2].conj().T
    cl, cr = np.trace(Pg @ casimir(JLp) @ Pg).real / 2, np.trace(Pg @ casimir(JRp) @ Pg).real / 2
    worst2 = max(worst2, min(abs(cl - 0.75) + abs(cr), abs(cr - 0.75) + abs(cl)),
                 max(np.abs(comm(j, H)).max() for j in JLp + JRp))
P(f"    Stab(S-hat) commutes with H and its ground doublet is one chiral sector (Casimirs 3/4, 0): max err {worst2:.1e}")
P("       (the degeneracy su(2) of 1227 is one chiral SU(2) of the stabiliser of the rotor's own direction)")

# ---------------------------------------------------------------- (e) L <-> R parity and the two phases
P("(e) parity L <-> R")
P(f"    Gamma_4 J_L Gamma_4 = J_R: err {max(np.abs(G[3]@a@G[3] - b).max() for a, b in zip(JL, JR)):.1e}")
y = rng.normal(size=3); D = 0.2
Hy = lambda yv: 0.5 * (yv @ yv + 2 * D**2) * I4 + D * (sum(yv[i] * G[i] for i in range(3)) + D * G[3])
P(f"    Gamma_4 H(y) Gamma_4 = H(-y): err {np.abs(G[3]@Hy(y)@G[3] - Hy(-y)).max():.1e}  -> parity maps each phase to itself (law depends on |y|)")
P(f"    chirality commutes with Spin(4)_(5) but anticommutes with M: chi H(y) chi = const - D M ; spectrum check "
  f"{np.abs(np.sort(np.linalg.eigvalsh(chi5@Hy(y)@chi5)) - np.sort(0.5*(y@y+2*D**2) - D*np.linalg.eigvalsh(sum(y[i]*G[i] for i in range(3))+D*G[3]))).max():.1e}")
P("    no internal unitary maps the free rotor onto the blocked one in the same field: ground energies")
for yy in (1e-2, 0.1, 1.0):
    D = 0.2; E = np.hypot(D, yy)
    P(f"      y={yy:5.2f}, Delta={D}: free {0.5*(E-D)**2:.6e}  blocked {0.5*yy**2:.6e}  (difference Delta(Delta-E) = {D*(D-E):.3e})")
P("      and for the bundle F_1 - F_0 = Gtilde(y) < 0 for every y > 0: spectra differ -> no symmetry can exchange the phases.")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
