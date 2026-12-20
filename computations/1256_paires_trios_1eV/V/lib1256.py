"""lib1256 : constantes et fonctions pour le dossier 1256 (V).
Charge : paire de trios, m_p c^2 = 1 eV (décision de l'auteur, 20 déc. 2026).
Unités SI sauf mention ; énergies en eV quand le nom finit par _eV.
"""
import numpy as np

hbar = 1.054571817e-34
c = 299792458.0
G = 6.67430e-11
eV = 1.602176634e-19
kB = 1.380649e-23
kpc = 3.085677581e19
hbarc_eVm = hbar * c / eV          # 1.9733e-7 eV m
Msun = 1.98847e30
pc = kpc / 1e3

# constantes GKR (CONTEXTE.md, v27)
a0 = 1.132e-10
sig_star = 248e3
eps_L = 5.50e-10
Pi0 = 3.45e-15
K_u = 4e29
kappa_v27 = 0.1 * kpc**2
kappa_Lya = 2e-9 * kpc**2           # borne Lyman-alpha de la v27 (reprise, non redérivée)

# masses
mp_eV = 1.0                          # masse de la paire = masse de la charge
def kg(m_eV):
    return m_eV * eV / c**2

# densités de charge (mêmes que 1241)
rho_bg0 = 2.2e-27
ENV = [
    ("fond aujourd'hui", rho_bg0, None),
    ("fond à z = 1100", rho_bg0 * 1101**3, None),
    ("Voie lactée à r_ex", 1.2e-24, 150e3),
    ("1e-22 kg/m3", 1e-22, 150e3),
    ("voisinage solaire", 6.8e-22, 150e3),
    ("centre de naine", 6.8e-21, 10e3),
]

# échelle E0 de la v27
E0_eV = (a0**2 * hbar**3 * c**3 / (96 * G))**0.25 / eV
E0b_eV = np.sqrt(24) * E0_eV


def mt_of_eb(eb_eV, mp=mp_eV):
    """masse du trio : m_p = 2 m_t - eps_b."""
    return 0.5 * (mp + eb_eV)


def a_scatt(mt_eV, eb_eV):
    """longueur de diffusion (portée nulle) a = hbar / sqrt(m_t eps_b)."""
    return hbarc_eVm / np.sqrt(mt_eV * eb_eV)


def n_pairs(rho, mp=mp_eV):
    return rho / kg(mp)


def kF_trios(rho, g=2, mp=mp_eV):
    """k_F des trios, n_trio = 2 n_p, g états internes."""
    return (6 * np.pi**2 * 2 * n_pairs(rho, mp) / g)**(1.0 / 3.0)


def fermi_gas(kF_eV, m_eV, g):
    """gaz de Fermi relativiste idéal à T = 0 (unités naturelles, eV).
    Renvoie n (eV^3), eps_tot (eV^4, avec repos), P (eV^4)."""
    from scipy.integrate import quad
    n = g * kF_eV**3 / (6 * np.pi**2)
    e = g / (2 * np.pi**2) * quad(lambda k: k**2 * np.sqrt(k**2 + m_eV**2), 0, kF_eV)[0]
    P = g / (6 * np.pi**2) * quad(lambda k: k**4 / np.sqrt(k**2 + m_eV**2), 0, kF_eV)[0]
    return n, e, P


def leggett(inv_kfa):
    """Équations de Leggett à T = 0 (champ moyen, non relativiste).
    Énergies en E_F, impulsions en k_F. Renvoie mu, Delta, fraction condensée."""
    from scipy.integrate import quad
    from scipy.optimize import fsolve

    def E(x, mu, D):
        return np.sqrt((x * x - mu)**2 + D * D)

    def eqs(p):
        mu, lD = p
        D = np.exp(lD)
        gap = quad(lambda x: x * x * (1 / E(x, mu, D) - 1 / (x * x)) if x > 0 else -1.0,
                   0, np.inf, limit=400)[0]
        num = 1.5 * quad(lambda x: x * x * (1 - (x * x - mu) / E(x, mu, D)), 0, np.inf, limit=400)[0]
        return [(2 / np.pi) * gap + inv_kfa, num - 1]

    # point de départ : interpolation BCS/BEC
    if inv_kfa > 0.5:
        mu0 = -inv_kfa**2
        D0 = np.sqrt(16 / (3 * np.pi) * inv_kfa)
    else:
        mu0, D0 = 0.6, 0.7
    sol = fsolve(eqs, [mu0, np.log(D0)], full_output=True)
    mu, lD = sol[0]
    D = np.exp(lD)
    fc = 0.75 * quad(lambda x: x * x * D * D / E(x, mu, D)**2, 0, np.inf, limit=400)[0]
    return mu, D, fc, max(abs(v) for v in eqs([mu, lD]))
