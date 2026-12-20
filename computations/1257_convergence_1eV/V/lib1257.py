"""
1257 / V -- bibliotheque commune (constantes SI, contact v27, gaz de Bose sature non relativiste).
Ecrit par V, independant ; reprend les conventions de 1111/V (t4_numbers.py) pour comparaison.
"""
import numpy as np

G = 6.674e-11; c = 2.998e8; hbar = 1.054572e-34; h = 2 * np.pi * hbar
eV = 1.602177e-19; Msun = 1.989e30; pc = 3.0857e16; kpc = 1e3 * pc; Mpc = 1e6 * pc
Gyr = 3.156e16; yr = 3.156e7
a0 = 1.132e-10; sst = 248e3; kappa = 0.1 * kpc**2
Pi0 = 3.45e-15                      # J/m^3 (CONTEXTE)
H0 = 67.4e3 / Mpc
rho_crit = 3 * H0**2 / (8 * np.pi * G)
rho_bar = 0.26 * rho_crit           # moyenne cosmique de la charge (convention 1111)
zeta32, zeta52 = 2.6123753, 1.3414873
t_age = 13.8 * Gyr


def mass(m_eV):
    return m_eV * eV / c**2


# ---------- contact v27 : g_c = 4 pi G kappa lambda^3 m^2 ; a = G kappa lambda^3 m^3 / hbar^2 ; sigma = 8 pi a^2
def a_contact(m_eV, kap=kappa, lam=1.0):
    return G * kap * lam**3 * mass(m_eV)**3 / hbar**2


def sigma_contact(m_eV, kap=kappa, lam=1.0):
    return 8 * np.pi * a_contact(m_eV, kap, lam)**2


def sig_m(m_eV, kap=kappa):         # m^2/kg
    return sigma_contact(m_eV, kap) / mass(m_eV)


def cm2g(x):                         # m^2/kg -> cm^2/g
    return x * 10.0


# ---------- loi (regime profond, zone plate) ----------
def rho_law(V, r):
    return V**2 / (4 * np.pi * G * r**2)


# ---------- gaz de Bose sature (mu = 0), non relativiste ----------
def lam_T(m_eV, kT):
    return np.sqrt(2 * np.pi * hbar**2 / (mass(m_eV) * kT))


def nT(m_eV, kT):
    return zeta32 / lam_T(m_eV, kT)**3


def uT(m_eV, kT):                    # densite d'energie cinetique
    return 1.5 * zeta52 * kT / lam_T(m_eV, kT)**3


def PT(m_eV, kT):
    return zeta52 * kT / lam_T(m_eV, kT)**3


def kT_from_u(m_eV, u):
    m = mass(m_eV)
    A = 1.5 * zeta52 * (m / (2 * np.pi * hbar**2))**1.5
    return (u / A)**0.4


def kT_max_degenerate(m_eV, rho):
    """plus grande temperature pour laquelle une densite rho reste saturee (rho >= m n_T)."""
    m = mass(m_eV)
    n = rho / m
    # n = zeta32 (m kT / 2 pi hbar^2)^{3/2}
    return (n / zeta32)**(2 / 3) * 2 * np.pi * hbar**2 / m


def galaxy(name, V, r_ex_kpc, R_w_kpc):
    Mb = V**4 / (G * a0)
    r_ex = r_ex_kpc * kpc; R_w = R_w_kpc * kpc
    Mc = V**2 * r_ex / G             # charge de la loi jusqu'a r_ex
    return dict(name=name, V=V, Mb=Mb, r_ex=r_ex, R_w=R_w, Mc=Mc)
