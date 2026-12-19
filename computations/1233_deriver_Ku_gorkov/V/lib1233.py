"""Dossier 1233 - verifier V. Own helpers: constants, rotor layers, 4-state (Clifford Cl4) realisation.

Units (astro): kpc, km/s, Msun ; energy density Msun (km/s)^2/kpc^3 ; stiffness K in Msun (km/s)^2/kpc.
Rotor units: layer norm Delta in [0, 1/3] (units of B), reduced field y ; B = 6 a0 ; eps_L = B^2/4piG.
Microscopic reading of the written cohesion (derived in V_1233.md, Q2):
    (kappa/2) 4piG lam |grad X|^2 = (kappa/2) lam eps_L |grad <d>|^2 , since 4piG X = B <d>.
"""
import numpy as np

# ---------------- constants ----------------
G = 4.30091e-6                 # kpc (km/s)^2 / Msun
FOURPIG = 4 * np.pi * G
KPC_M, MSUN = 3.0857e19, 1.98847e30
G_SI, C_SI = 6.674e-11, 2.99792458e8
UNIT_P = MSUN * 1e6 / KPC_M**3  # J/m^3 per Msun (km/s)^2/kpc^3
UNIT_K = MSUN * 1e6 / KPC_M     # J/m   per Msun (km/s)^2/kpc
A0_SI = 1.132e-10
A0 = A0_SI * KPC_M / 1e6        # (km/s)^2/kpc
SIGS = 248.0                    # km/s  [A]
KAPPA = 0.1                     # kpc^2 [A]
KU_SI = 4e29                    # J/m   [A]
KU = KU_SI / UNIT_K
ALPHA = 3e-6
LKH = ALPHA / (1 - 2 * ALPHA)
H0 = 67.4                       # km/s/Mpc
H0_SI = H0 * 1e3 / (KPC_M * 1e3)
OL = 0.6847
B_ROT = 6 * A0
EPS_L = B_ROT**2 / FOURPIG      # vacuum energy carried by the rotors [P]
# Pi0 = (P/2) lam_kh 9 H0^2/c^2 , P = c^4/8piG
PI0_SI = (C_SI**4 / (8 * np.pi * G_SI)) / 2 * LKH * 9 * H0_SI**2 / C_SI**2
PI0 = PI0_SI / UNIT_P

DMAX = 1.0 / 3.0                # layer cut-off (units of B)
M2 = DMAX**2 / 3                # <Delta^2> uniform = 1/27
M1 = DMAX / 2                   # <Delta>   uniform = 1/6


def V_inf(K=KU):
    """Hardy threshold of an isothermal halo, V_inf^2 = 2 G K / (pi sigma*^2)"""
    return np.sqrt(2 * G * K / (np.pi * SIGS**2))


def layers(n=4000):
    """Gauss-Legendre nodes/weights for the uniform average over Delta in [0, 1/3] (weights sum to 1)"""
    x, w = np.polynomial.legendre.leggauss(n)
    return DMAX * (x + 1) / 2, w / 2


# ---------------- classical rotor of layer Delta ----------------
def S_active(y, D):
    """ground state of an active rotor: S = Delta (y, Delta)/E  (tangent part d, 4th component z)"""
    E = np.sqrt(D**2 + y**2)
    return D * y / E, D * D / E


def contrast_chord2(y, D):
    """|S_a - S_b|^2 = 2 Delta^2 (1 - Delta/E), S_b = (0, Delta)"""
    E = np.sqrt(D**2 + y**2)
    return 2 * D**2 * (1 - D / E)


def tilt_angle(y, D):
    """angle between S_a and S_b"""
    return np.arctan2(y, D)


# ---------------- 4-state realisation (Cl4 inside Spin(5)) ----------------
sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]], complex)
sz = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)
GAM = [np.kron(sx, sx), np.kron(sx, sy), np.kron(sx, sz), np.kron(sz, I2)]   # Gamma_1..3 (tangent), Gamma_4
GAM5 = np.kron(sy, I2)
I4 = np.eye(4, dtype=complex)


def H_rotor(y, D):
    """H = (y^2 + 2 Delta^2)/2 + Delta M, M = y Gamma_1 + Delta Gamma_4 (field along axis 1)"""
    return 0.5 * (y**2 + 2 * D**2) * I4 + D * (y * GAM[0] + D * GAM[3])


def S_op(D):
    """internal-vector operators S = -Delta Gamma  (so that H = y^2/2 + Delta^2 - (y, Delta).S)"""
    return [-D * g for g in GAM]


def P_minus():
    """projector on Gamma_4 = -1 (the blocked subspace, dossier 1227)"""
    return (I4 - GAM[3]) / 2


def iso_minus():
    """isometry C^2 -> Gamma_4 = -1 subspace (columns = orthonormal basis)"""
    w, v = np.linalg.eigh(GAM[3])
    return v[:, w < 0]
