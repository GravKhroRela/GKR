"""1232 Q2 (and Q4) - condensation energy of the rotors in the right ensemble; the v27 sentence
'le gain manquant serait de signe oppose a la reaction de champ des rotors et depasserait de 8 a 20 fois leur
co-energie locale'; field-dependent stiffness K(q) applied to the wall family; variational theorem for rotor couplings.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1232/V')
import numpy as np
from scipy.integrate import simpson
from lib1232 import (G, FOURPIG, A0, SIGS, PI0, KU, MW, N_MW, V, dV, U1, U1_star, wall_profile, required_gain)

print("=== A. activation energy of the rotors at fixed charge (Gauss) vs fixed field ===")
print(" fixed charge: e(lam) - e(0) = [lam V(q) + lam(2-lam) q^2/2]/4piG  (no latent heat, no penalty)")
for qa in [0.003, 0.016, 0.046, 0.1, 0.5]:
    q = qa * A0
    lam = np.linspace(0, 1, 11)
    de = (lam * V(q) + lam * (2 - lam) * q**2 / 2) / FOURPIG
    slope_min = np.min(np.gradient(de, lam))
    print(f"   q = {qa:5.3f} a0: e(1)-e(0) = U1(q)/4piG = {U1(q)/FOURPIG/PI0:9.4f} PI0 (q^2/8piG = {q**2/(2*FOURPIG)/PI0:9.4f});"
          f" min d e/d lam = {slope_min/PI0:.4f} PI0 > 0 : COST ;  fixed field g = q: -U1*(g)/4piG = {-U1_star(q)[0]/FOURPIG/PI0:9.4f} PI0 : GAIN")
print(" zero field: F(0,u) = 0 -> no condensation energy of the rotors at all (BCS: N(0)Delta^2/2 > 0 at H = 0).")
print(" linear dielectric at fixed free charge D: u = D^2/(2 eps) decreases with eps (gain); GKR at fixed charge: cost.")
print("   reason: the medium cancels an ATTRACTION (the charge's own gravity, binding -q^2/8piG) instead of a repulsion.")

print("\n=== B. the v27 sentence: required gain vs local rotor field energies (MW, 1216/1230 family) ===")
print(" r0   w   R_h | F_v27 | J(mid) | U1*(g)/4piG(mid) | ratio mid | <J>/<U1*> (|lam'| weights) | P_q(mid) | F check")
for r0, w in [(180, 100), (250, 100), (180, 300), (180, 600), (250, 600)]:
    P = wall_profile(r0, w, npts=40000)
    J, Pq = required_gain(P)
    r, lam, lamp = P['r'], P['lam'], P['lamp']
    g = P['gb'] + P['q']
    i = np.argmin(np.abs(lam - 0.5))
    mid = (lam > 1e-6) & (lam < 1 - 1e-6)
    Us = np.zeros_like(r); Us[mid] = U1_star(g[mid]) / FOURPIG
    Fj = simpson(-lamp * J, x=r)
    wJ = simpson(np.abs(lamp) * J, x=r); wU = simpson(np.abs(lamp) * Us, x=r)
    print(f" {r0:3d} {w:3d} {r0+w/2:4.0f} | {Fj/PI0:6.2f} | {J[i]/PI0:6.2f} | {Us[i]/PI0:8.3f} | {J[i]/Us[i]:6.1f} |"
          f" {wJ/wU:6.1f} | {Pq[i]/PI0:6.3f} (cost) | J>0 everywhere? {np.all(J[mid]>-1e-9*PI0)}")
print(" (J > 0 = a GAIN of activation needed; P_q = [U1 + (1-2lam)q^2/2]/4piG >= 0 = the rotors' own-field reaction, a COST)")

print("\n=== C. wall family with a field-dependent stiffness K(q) = K_u (q/q_d)^2 (diagnostic) ===")
print(" F_K = Pi(lam_c) + B_K + C - J_c, B_K = int K u'^2 (4piG rho/q) dr (0 where no charge in the wall); charge force from dK/dq neglected [Ca]")
for qd_a0 in [0.1, 0.3]:
    qd = qd_a0 * A0
    for r0, w in [(180, 25), (180, 100), (250, 100), (180, 600), (250, 600)]:
        P = wall_profile(r0, w, npts=40000)
        J, Pq = required_gain(P)
        r, up, q, rho = P['r'], P['up'], P['q'], P['rho']
        F = simpson(-P['lamp'] * J, x=r)
        B = simpson(2 * KU * up**2 / r, x=r)
        Kq = KU * (q / qd)**2
        BK = simpson(Kq * up**2 * FOURPIG * rho / q, x=r)
        print(f"   q_d={qd_a0} a0  r0={r0} w={w}: F_v27 = {F/PI0:6.2f}, B(K_u) = {B/PI0:6.2f}, B_K = {BK/PI0:.2e} -> F_K = {(F-B+BK)/PI0:6.2f} PI0")

print("\n=== D. variational theorem for any rotor-level coupling (four-state realisation) ===")
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
Gam = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s3, I2)]   # Cl4: G1..G3 spatial, G4 'internal'
Gam5 = np.kron(s2, I2)
for a in range(4):
    for b in range(4):
        ac = Gam[a] @ Gam[b] + Gam[b] @ Gam[a]
        assert np.allclose(ac, 2 * (a == b) * np.eye(4))
Pm = (np.eye(4) - Gam[3]) / 2                     # projector Gamma4 = -1 (blocked sector)
Ub = np.linalg.eigh(Pm)[1][:, 2:]                 # basis of the blocked sector
rng = np.random.default_rng(1232)
def H_free(y, Dl):
    M = sum(y[i] * Gam[i] for i in range(3)) + Dl * Gam[3]
    return 0.5 * (y @ y + 2 * Dl**2) * np.eye(4) + Dl * M
worst = np.inf
for _ in range(20000):
    y = rng.normal(size=3) * rng.uniform(0, 1); Dl = rng.uniform(0, 1 / 3)
    A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); W = (A + A.conj().T) * rng.uniform(0, 2)
    H = H_free(y, Dl) + W
    Ef = np.linalg.eigvalsh(H)[0]; Eb = np.linalg.eigvalsh(Ub.conj().T @ H @ Ub)[0]
    worst = min(worst, Eb - Ef)
print(f"   min over 20000 random (y, Delta, W): E_blocked - E_free = {worst:.3e}  (>= 0: activation never costs at rotor level)")
y = np.array([0.0, 0.0, 0.0]); Dl = 0.2
print(f"   zero field, W = 0: E_free = {np.linalg.eigvalsh(H_free(y,Dl))[0]:.2e}, E_blocked = {np.linalg.eigvalsh(Ub.conj().T@H_free(y,Dl)@Ub)[0]:.2e}"
      " -> active and blocked rotors are the same state at zero field")
y = np.array([0.4, 0.0, 0.0])
J23 = 0.5j * Gam[1] @ Gam[2]                     # rotation generator about the field axis (commutes with M and Gamma4)
for h in [0.0, 0.1, 0.3]:
    H = H_free(y, Dl) + h * J23
    print(f"   'Zeeman' h*J_y, h = {h}: E_free = {np.linalg.eigvalsh(H)[0]:+.5f}, E_blocked = {np.linalg.eigvalsh(Ub.conj().T@H@Ub)[0]:+.5f},"
          f" difference = {np.linalg.eigvalsh(Ub.conj().T@H@Ub)[0]-np.linalg.eigvalsh(H)[0]:.5f}")
for h in [0.0, 0.1, 0.3]:
    H = H_free(np.zeros(3), Dl) + h * Gam5
    print(f"   off-diagonal coupling h*Gamma5 at zero field, h = {h}: E_free = {np.linalg.eigvalsh(H)[0]:+.5f},"
          f" E_blocked = {np.linalg.eigvalsh(Ub.conj().T@H@Ub)[0]:+.5f}  (Van Vleck gain of the ACTIVE rotor)")
