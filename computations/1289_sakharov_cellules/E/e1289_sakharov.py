"""1289 — Recette de Sakharov appliquée au vide des cellules de la GKR.
(A) Terme d'Einstein induit : 1/(16 pi G_ind) = N Lambda^2 / (96 pi^2) (unités naturelles), coupure Lambda = p_F c.
(B) Raideur de polarisation : 4 pi G chi_P ~ 8 pi G m_g^2 / (l J_c) pour un dipôle m_g l par cellule (n = 1/l^3).
"""
import numpy as np
hbar=1.054571817e-34; c=2.99792458e8; eV=1.602176634e-19; G=6.6743e-11
mP=np.sqrt(hbar*c/G); mPeV=mP*c**2/eV
for N in (4, 8):
    for pF in (60e-3, 90e-3):
        print(f"(A) N={N} p_Fc={pF*1e3:.0f} meV : G_ind/G = {mPeV**2/(16*np.pi*N*pF**2/(96*np.pi**2)):.1e}")
for ell in (7e-6, 11e-6):
    for Jc in (0.9e-6, 3.5e-6):
        J=Jc*eV; mf=1.375*eV/c**2
        print(f"(B) l={ell*1e6:.0f} um J_c={Jc*1e6:.1f} ueV : 4piG chi_P(m_g=m_f) = {8*np.pi*G*mf**2/(ell*J):.1e} ; "
              f"m_g requis = {np.sqrt(ell*J/(8*np.pi*G))/mP:.2e} m_P ; sqrt(l J_c/hbar c) = {np.sqrt(ell*J/(hbar*c)):.2e}")
