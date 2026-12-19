"""Q1 - what distinguishes an active rotor from a blocked one, at zero field?

A. constants and the 1173 relation
B. classical rotor (S = (d, z), |S| = Delta): active vs blocked at y = 0 ; tilt stiffness ; susceptibility
C. 4-state realisation: ground space at y = 0 vs blocked space ; <S>, <S_d^2>
D. two coupled rotors (exact diagonalisation) with a quantum cohesion W = (J/2)|S_i - S_j|^2 at y = 0,
   two prescriptions for the blocked rotor: (Qa) compress the total H on Gamma_4 = -1 (Rayleigh-Ritz, 1227),
   (Qb) blocked = 2-state system with S_b = (0,0,0,Delta) (compress the operators first)
E. Gor'kov-type bound from the background (1232: epsilon_c < 0.46 Pi0)
"""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1233/V")
import numpy as np
from lib1233 import (G, A0, SIGS, KAPPA, KU, KU_SI, UNIT_K, UNIT_P, EPS_L, PI0, PI0_SI, B_ROT, M1, M2,
                     V_inf, layers, S_active, contrast_chord2, GAM, I4, H_rotor, S_op, P_minus, iso_minus)

np.set_printoptions(precision=5, suppress=True)
print("=== A. constants ===")
print(f"a0 = {A0:.2f} (km/s)^2/kpc ; K_u = {KU:.4e} Msun(km/s)^2/kpc = {KU_SI:.2e} J/m ; Pi0 = {PI0:.4e} ({PI0_SI:.3e} J/m^3)")
print(f"eps_L = B^2/4piG = {EPS_L:.4e} = {EPS_L*UNIT_P:.3e} J/m^3 ; eps_L/Pi0 = {EPS_L/PI0:.4e}")
print(f"V_inf(K_u) = {V_inf():.3f} km/s ; ell = sqrt(K_u/Pi0) = {np.sqrt(KU/PI0):.1f} kpc")
K1173 = 0.75 * np.pi**2 * KAPPA * EPS_L
print(f"(3pi^2/4) kappa eps_L = {K1173:.4e} = {K1173*UNIT_K:.3e} J/m ; ratio to K_u = {K1173/KU:.4f} ; V_inf from it = {V_inf(K1173):.3f} km/s")
print(f"3/4 = <D>^2/<D^2> = {M1**2/M2:.6f} ; 2<D^2> = {2*M2:.6f} (2/27 = {2/27:.6f})")

print("\n=== B. classical rotor ===")
D, w = layers(2000)
Sa = S_active(0.0, D)
print(f"y = 0: max |S_a - S_b| over layers = {np.max(np.hypot(Sa[0], Sa[1]-D)):.1e}  (active and blocked coincide)")
# tilt cost of an active rotor at y = 0 : Delta(Delta - z) = Delta^2 (1 - cos phi) ; blocked: phi = 0 imposed
phi = 0.1
print(f"tilt by phi = {phi}: active cost Delta^2(1-cos phi) -> <.> = {np.sum(w*D**2*(1-np.cos(phi))):.4e} ; blocked: forbidden (d = 0)")
# susceptibility: e_act(y) = (E - Delta)^2/2, e_blk = y^2/2 ; second derivative at y -> 0
for y in [1e-4, 1e-3, 1e-2]:
    h = y * 1e-2
    e = lambda yy: np.sum(w * 0.5 * (np.sqrt(D**2 + yy**2) - D)**2)
    d2 = (e(y + h) - 2 * e(y) + e(y - h)) / h**2
    print(f"  y = {y:.0e}: d2e_act/dy2 = {d2:.4f} (blocked: 1) ; F''(y) for lam = 1: {d2:.4f}")
for y in [0.0, 0.01, 0.0174, 0.05, 0.1, 0.3, 1.0, 10.0]:
    print(f"  y = {y:6.4f}: <|S_a-S_b|^2> = {np.sum(w*contrast_chord2(y, D)):.6f}   (2<D^2> = {2*M2:.6f})")

print("\n=== C. 4-state realisation ===")
Dl = 0.2
H0 = H_rotor(0.0, Dl)
ev, vec = np.linalg.eigh(H0)
print(f"Delta = {Dl}: spectrum at y = 0: {ev.real}  (2 Delta^2 = {2*Dl**2})")
Pg = vec[:, :2] @ vec[:, :2].conj().T
print(f"|| P_ground - P_minus || = {np.linalg.norm(Pg - P_minus()):.1e}  (ground space at y=0 = blocked space)")
S = S_op(Dl)
Sexp = [np.trace(Pg @ s).real / 2 for s in S]
print(f"<S> in ground space (active, y=0) = {np.round(Sexp, 6)} ; blocked: (0,0,0,{Dl})")
Sd2 = sum(np.trace(Pg @ s @ s).real / 2 for s in S[:3])
Pm = P_minus()
Sd2_b_first = sum(np.trace(Pm @ (Pm @ s @ Pm) @ (Pm @ s @ Pm)).real / 2 for s in S[:3])
print(f"<S_d^2>: active ground = {Sd2:.4f} (3 Delta^2 = {3*Dl**2:.4f}) ; blocked, operators compressed first = {Sd2_b_first:.4f} ;"
      f" blocked, square compressed = {Sd2:.4f}")
# Gamma_a Gamma_a
GG = sum(np.kron(g, g) for g in GAM)
print(f"eigenvalues of sum_a=1..4 Gamma_a x Gamma_a: {np.unique(np.round(np.linalg.eigvalsh(GG), 8))}")
GG3 = sum(np.kron(g, g) for g in GAM[:3])
print(f"eigenvalues of sum_a=1..3 Gamma_a x Gamma_a: {np.unique(np.round(np.linalg.eigvalsh(GG3), 8))}")

print("\n=== D. two rotors with quantum cohesion W = (J/2)|S_i - S_j|^2 at y = 0 (energies in Delta^2) ===")


def two_site(J, D1, D2, kind, presc):
    """kind: 'AA','AB','BB' ; presc 'Qa' (compress total H) or 'Qb' (compress operators first)"""
    S1, S2 = S_op(D1), S_op(D2)
    H1, H2 = H_rotor(0.0, D1), H_rotor(0.0, D2)
    if presc == 'Qa':
        Htot = np.kron(H1, I4) + np.kron(I4, H2)
        Htot = Htot + 0.5 * J * sum((np.kron(a, I4) - np.kron(I4, b)) @ (np.kron(a, I4) - np.kron(I4, b)) for a, b in zip(S1, S2))
        V = iso_minus()
        U1 = I4 if kind[0] == 'A' else V
        U2 = I4 if kind[1] == 'A' else V
        U = np.kron(U1, U2)
        return np.linalg.eigvalsh(U.conj().T @ Htot @ U)[0].real
    # Qb: blocked site is a 2-state system with S_b = (0,0,0,Delta) 1 and H_b = 0 at y = 0
    def site(Dx, Sx, Hx, act):
        if act:
            return Hx, Sx, 4
        return np.zeros((2, 2), complex), [np.zeros((2, 2), complex)] * 3 + [Dx * np.eye(2, dtype=complex)], 2
    Ha, Sa_, na = site(D1, S1, H1, kind[0] == 'A')
    Hb, Sb_, nb = site(D2, S2, H2, kind[1] == 'A')
    Ia, Ib = np.eye(na), np.eye(nb)
    Htot = np.kron(Ha, Ib) + np.kron(Ia, Hb)
    Htot = Htot + 0.5 * J * sum((np.kron(a, Ib) - np.kron(Ia, b)) @ (np.kron(a, Ib) - np.kron(Ia, b)) for a, b in zip(Sa_, Sb_))
    return np.linalg.eigvalsh(Htot)[0].real


Dl = 0.2
for presc in ['Qa', 'Qb']:
    print(f"prescription {presc}:")
    print("   J/D^2      E_AA       E_AB       E_BB    bulk(AA-BB)  bond cost AB-(AA+BB)/2")
    for jr in [0.01, 0.1, 1.0, 10.0, 100.0, 1e4]:
        J = jr  # W = (J/2)|S_i-S_j|^2 with S ~ Delta: energies scale as J Delta^2
        e = {k: two_site(J, Dl, Dl, k, presc) / Dl**2 for k in ['AA', 'AB', 'BB']}
        print(f"  {jr:8.2g} {e['AA']:10.4f} {e['AB']:10.4f} {e['BB']:10.4f} {e['AA']-e['BB']:11.4f} {e['AB']-(e['AA']+e['BB'])/2:12.4f}")
# second-order check, Qa, weak coupling: E_AA - E_BB ~ -(J Delta^2)^2 * 3/(4 Delta^2) ?
J = 1e-3
eAA = two_site(J, Dl, Dl, 'AA', 'Qa'); eBB = two_site(J, Dl, Dl, 'BB', 'Qa')
print(f"Qa weak coupling J = {J}: (E_AA - E_BB)/(J^2 Delta^2) = {(eAA-eBB)/(J**2*Dl**2):.4f}  (Van Vleck, 2nd order)")
# Rayleigh-Ritz: Qa always E_A <= E_B
rng = np.random.default_rng(1)
worst = np.inf
for _ in range(400):
    J = 10**rng.uniform(-2, 3); d1, d2 = rng.uniform(0.01, 1/3, 2)
    eAA = two_site(J, d1, d2, 'AA', 'Qa'); eAB = two_site(J, d1, d2, 'AB', 'Qa'); eBB = two_site(J, d1, d2, 'BB', 'Qa')
    worst = min(worst, eAB - eAA, eBB - eAB)
print(f"Qa, 400 random (J, D1, D2): min(E_AB - E_AA, E_BB - E_AB) = {worst:.3e} >= 0 (activity always favoured, Rayleigh-Ritz)")

print("\n=== E. Gor'kov-type bound from the background ===")
# GL identity for psi = sqrt(lam): K_u (grad u)^2/2 ~ (2K_u/pi^2)|grad psi|^2 = 2 xi^2 eps_c |grad psi|^2  ->  K = pi^2 xi^2 eps_c
epsc_max = 0.46 * PI0
for xi2, lab in [(KAPPA, "xi^2 = kappa"), (1.0, "xi = 1 kpc"), (100.0, "xi = 10 kpc")]:
    Kmax = np.pi**2 * xi2 * epsc_max
    print(f"  {lab:12s}: K <= pi^2 xi^2 (0.46 Pi0) = {Kmax:.3e} = {Kmax/KU:.2e} K_u")
xi_need = np.sqrt(KU / (np.pi**2 * epsc_max))
print(f"  xi needed for K_u with eps_c = 0.46 Pi0: {xi_need:.0f} kpc ; with xi = sqrt(kappa): eps_c = K_u/(pi^2 kappa) = {KU/(np.pi**2*KAPPA):.3e} = {KU/(np.pi**2*KAPPA)/PI0:.3e} Pi0 = {KU/(np.pi**2*KAPPA)/EPS_L:.3f} eps_L")
