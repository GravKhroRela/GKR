"""1288 — Entraînement d'Andreev–Bashkin entre le condensat de la charge et le vide,
au second ordre du contact g n_c n_psi. Écart au principe d'équivalence de la charge.

rho_dr = (2 g^2 hbar^2 / 3) ∫ d^3q/(2π)^3 q^2 [n_c S_c(q)] [n_psi S_psi(q)] / (hbar ω_c + hbar ω_psi)^3
S_c = hbar q^2 / (2 m ω_c), ω_c = q sqrt(c_c^2 + (hbar q / 2m)^2) ; S_psi = hbar q^2 / (2 m_f c_F q), c_F = v_F/√3.
Borne (ω_c négligée) : δm/m ≤ (4/3π²) m_f^3/(μ² m) (k_F a_BF)^2  (= 0,152 (k_F a_BF)^2 pour m_f = m/2).
"""
import numpy as np
from scipy.integrate import quad

hbar = 1.054571817e-34; c = 2.99792458e8; eV = 1.602176634e-19
m = 2.75*eV/c**2

def dm_over_m(pFc_meV, aBF_nm, mf_over_m=0.5, cc=1e3, with_wc=True):
    mf = mf_over_m*m; kF = pFc_meV*1e-3*eV/(hbar*c); a = aBF_nm*1e-9
    mu = m*mf/(m+mf); g = 2*np.pi*hbar**2*a/mu
    nF = 2*kF**3/(3*np.pi**2)            # quatre saveurs
    cF = hbar*kF/mf/np.sqrt(3)
    def f(q):
        wc = q*np.sqrt(cc**2 + (hbar*q/(2*m))**2); wF = cF*q
        Sc = hbar*q**2/(2*m*wc); SF = hbar*q**2/(2*mf*wF)
        den = (hbar*((wc if with_wc else 0) + wF))**3
        return 4*np.pi*q**2/(2*np.pi)**3*q**2*Sc*SF/den
    I = quad(f, 0, kF, limit=400, points=[1e-3, 1, 1e3])[0]
    return (2/3)*g**2*hbar**2*nF*I/m, (4/(3*np.pi**2))*mf**3/(mu**2*m)*(kF*a)**2

if __name__ == "__main__":
    for pF in (60, 90):
        for a in (0.2, 1.0):
            full, _ = dm_over_m(pF, a); bound_num, bound = dm_over_m(pF, a, with_wc=False)
            print(f"p_Fc={pF} meV a_BF={a} nm : δm/m = {full:.2e} (borne {bound_num:.2e}, analytique {bound:.2e})")
