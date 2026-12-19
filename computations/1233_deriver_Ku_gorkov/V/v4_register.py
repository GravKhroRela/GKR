"""Q2 (hypothesis) - an activity pseudo-spin (1227 'qubit d'activite', [P]) per site, nearest-neighbour coupling
    H = - sum_<ij> [ J_xy (Sx Sx + Sy Sy) + J_z Sz Sz ] , spin 1/2, Bloch angle theta = pi u, lam = sin^2(theta/2).
Checks: (1) isotropic (Heisenberg) coupling -> exactly (K/2)(grad u)^2 with K = pi^2 J/(4 d), no bulk term;
(2) anisotropy -> bulk term -(J_xy - J_z) lam(1-lam) per bond ; (3) bound on the anisotropy from the background
(article: attraction -(j/2) A_p^2 needs j < 2 Pi0) and from the selection (repulsion); (4) J/d needed for 1173.
"""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1233/V")
import numpy as np
from lib1233 import KAPPA, KU, EPS_L, PI0, SIGS


def chain_energy(u, d, Jxy, Jz):
    th = np.pi * u
    e = -(Jxy / 4) * np.sin(th[1:]) * np.sin(th[:-1]) - (Jz / 4) * np.cos(th[1:]) * np.cos(th[:-1])
    return np.sum(e)


d, J = 0.01, 1.0
x = np.arange(-20, 20 + d, d)
u = 0.5 * (1 + np.tanh(x / 3.0))                      # smooth wall, width >> d
E_iso = chain_energy(u, d, J, J) - (len(x) - 1) * (-J / 4)
du = np.gradient(u, d)
K = np.pi**2 * J / (4 * d)
E_cont = np.trapezoid(K / 2 * du**2, x) * d**0      # per unit area: energy per bond chain ~ per area d^2 -> compare per site column
# chain energy is per column of cross-section d^2 ; continuum energy density (K/2)(du)^2 integrated over x times d^2
print(f"(1) Heisenberg chain: wall energy per column = {E_iso:.6e} ; continuum (K/2)int(du)^2 d^2 with K = pi^2 J/4d: {E_cont*d**2:.6e}")
lam = np.sin(np.pi * u / 2)**2
for Jz in [1.0, 0.9, 0.0]:
    Ebulk = chain_energy(np.full(3, 0.5), d, J, Jz) / 2 - (-Jz / 4)
    print(f"(2) J_xy = 1, J_z = {Jz}: bulk energy per bond at lam = 1/2 (rel. to poles) = {Ebulk:+.4f} ; -(J_xy-J_z) lam(1-lam) = {-(1-Jz)*0.25:+.4f}")
# (3) bound: bulk pair attraction per volume -(3 (J_xy-J_z)/d^3) lam(1-lam) = -(j/2) A_p^2  ->  j = 6 (J_xy-J_z)/d^3 < 2 Pi0
# with K_u = pi^2 J/(4d): J/d = 4 K_u/pi^2  ->  (J_xy-J_z)/J < (Pi0/3) d^2 pi^2/(4 K_u)
for dd, lab in [(np.sqrt(KAPPA), "d = sqrt(kappa)"), (1e-3, "d = 1 pc"), (5.2e-55, "d ~ Planck length (1.6e-35 m)")]:
    print(f"(3) {lab:30s}: |J_xy - J_z|/J < {(PI0/3)*dd**2*np.pi**2/(4*KU):.2e}")
# (4) J/d needed for K_u = (3pi^2/4) kappa eps_L : pi^2 J/4d = 3pi^2/4 kappa eps_L -> J/d = 3 kappa eps_L
print(f"(4) 1173 in spin-1/2 normalisation: J/d = 3 kappa eps_L = {3*KAPPA*EPS_L:.4e} Msun(km/s)^2/kpc ;"
      f" natural rotor-norm coupling J/d = 4<D^2> kappa eps_L = (4/27) kappa eps_L -> ratio 81/4 = {3/(4/27):.2f}")
