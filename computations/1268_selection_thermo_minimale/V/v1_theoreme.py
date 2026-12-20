"""1268 / V / Q1 : theoreme de selection quand la composante normale n'est pas soutenue.
Lancer : python3 -I -B v1_theoreme.py > v1_theoreme_out.txt

(a) Potentiel chimique du condensat soutenu : mu_*/m = Phi_tot(r_d) (bord du condensat).
    Energie (baryons ponctuels fixes, condensat a la loi pour r < r_d, newtonien au-dela) :
    E(Mc) = -(1/4piG) int g_b q dV + (1/4piG) int_{r<r_d} V(q) dV - (1/8piG) int_{r>r_d} q^2 dV.
(b) Lecture N (normale jamais soutenue) : exces de fugacite ln z = (Phi(r_d)-Phi(r))/s_T^2 > 0.
(c) Lecture D (vide critique du domaine : toute la charge du domaine est soutenue) :
    raideur du reservoir interieur k_in = d^2 E_conv/dM^2 comparee a G/r_d.
(d) Stabilite (canonique) de l'enveloppe normale non soutenue au-dela de r_d :
    Q[nu] = (k_in/2) nu(r_d)^2 + (s_T^2/2) int nu'^2/(4 pi r^2 rho~) dr - (G/2) int nu^2/r^2 dr,
    nu = dM(<r), nu(R_B) = 0 ; rho~ = rho_s Li_{1/2}(z)/zeta(3/2) (Bose), = rho (Boltzmann).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.linalg import eigh
from lib1268 import *

print("=== (a) mu_* = m Phi_tot(r_d) : verification numerique ===")
Mb = 6.0e10
V = Vf(Mb)
print(f"M_b = {Mb:.2e} Msun, V_f = {V:.1f} km/s")


def rd_of_Mc(Mc):
    f = lambda lr: np.log(law_point(Mb, np.exp(lr))[2][0] / Mc)
    return np.exp(brentq(f, np.log(1e-3), np.log(1e5), xtol=1e-13))


def energy(Mc, rd=None):
    if rd is None:
        rd = rd_of_Mc(Mc)
    gb = lambda r: G * Mb / r ** 2
    qin = lambda r: law_point(Mb, r)[0][0]
    I1 = quad(lambda r: gb(r) * qin(r) * r ** 2, 0, rd, limit=400, epsabs=0, epsrel=1e-11)[0]
    I1 += quad(lambda r: gb(r) * G * Mc / r ** 2 * r ** 2, rd, np.inf, epsrel=1e-12)[0]
    I2 = quad(lambda r: Vpot(qin(r)) * r ** 2, 0, rd, limit=400, epsabs=0, epsrel=1e-11)[0]
    I3 = quad(lambda r: (G * Mc / r ** 2) ** 2 * r ** 2, rd, np.inf, epsrel=1e-12)[0]
    # facteurs 4 pi r^2 / (4 pi G) = r^2/G
    E = -I1 / G + I2 / G - 0.5 * I3 / G
    Wunc = -0.5 * I3 / G          # energie du champ non compense hors du domaine
    return E, E - Wunc, rd


def energy_B(Mc, B):
    """Vide critique jusqu'a B (fixe), condensat a la loi jusqu'a r_f(Mc) <= B."""
    rd = rd_of_Mc(Mc)
    gb = lambda r: G * Mb / r ** 2
    qin = lambda r: law_point(Mb, r)[0][0]
    qout = lambda r: G * Mc / r ** 2
    I1 = quad(lambda r: gb(r) * qin(r) * r ** 2, 0, rd, limit=400, epsabs=0, epsrel=1e-11)[0]
    I1 += quad(lambda r: gb(r) * qout(r) * r ** 2, rd, np.inf, epsrel=1e-12)[0]
    I2 = quad(lambda r: Vpot(qin(r)) * r ** 2, 0, rd, limit=400, epsabs=0, epsrel=1e-11)[0]
    I2 += quad(lambda r: Vpot(qout(r)) * r ** 2, rd, B, epsrel=1e-12)[0]
    I3 = quad(lambda r: qout(r) ** 2 * r ** 2, B, np.inf, epsrel=1e-12)[0]
    return -I1 / G + I2 / G - 0.5 * I3 / G, rd


print("(a1) Domaine critique = support du condensat (bord a r_d) :")
for rd_target in [100.0, 200.0, 300.0]:
    Mc0 = law_point(Mb, np.array([rd_target]))[2][0]
    h = 1e-3 * Mc0
    Ep, Ecp, rdp = energy(Mc0 + h)
    Em, Ecm, rdm = energy(Mc0 - h)
    E0, Ec0, rd0 = energy(Mc0)
    mu = (Ep - Em) / (2 * h)
    phi = -G * (Mb + Mc0) / rd0
    qd, rhod, _, _ = law_point(Mb, np.array([rd0]))
    U1 = 0.5 * qd[0] ** 2 + Vpot(qd[0])
    pred = phi + U1 / (4 * np.pi * G * rhod[0])
    print(f" r_d = {rd0:6.1f} kpc : dE/dM = {mu:.6e} ; Phi_tot(r_d) = {phi:.6e} ; "
          f"Phi_tot + U1(q_d)/(4piG rho_d) = {pred:.6e} (ecart {abs(mu/pred-1):.1e}) ; "
          f"marche = {(mu-phi)/V**2:.3f} V_f^2")
print("(a2) Vide critique jusqu'a B (bord cinematique), bord du condensat r_f < B :")
for rd_target, B in [(200.0, 700.0), (300.0, 1000.0), (300.0, 2000.0)]:
    Mc0 = law_point(Mb, np.array([rd_target]))[2][0]
    h = 1e-3 * Mc0
    Ep, _ = energy_B(Mc0 + h, B); Em, _ = energy_B(Mc0 - h, B); E0, rf = energy_B(Mc0, B)
    mu = (Ep - Em) / (2 * h)
    phi = -G * (Mb + Mc0) / rf
    chi = quad(lambda r: G * Mc0 / r ** 2 + Vprime(G * Mc0 / r ** 2), rf, B)[0]
    print(f" r_f = {rf:6.1f}, B = {B:6.0f} kpc : dE/dM = {mu:.6e} ; Phi_tot(r_f) + int_rf^B U1'(q) dr = "
          f"{phi+chi:.6e} (ecart {abs(mu/(phi+chi)-1):.1e}) ; marche au bord = {chi/V**2:.3f} V_f^2")


print("\n=== (b) Lecture N : ln z(r) = chi(r)/(m s_T^2), chi(r) = m int_r^B U1'(q_c) dr' (vide critique jusqu'a B) ===")
for rd, B in [(200.0, 700.0), (300.0, 1000.0), (600.0, 2000.0)]:
    Mcd = law_point(Mb, np.array([rd]))[2][0]
    U1p = lambda x: (G * Mb / x ** 2 + law_point(Mb, x)[0][0]) if x < rd else (G * Mcd / x ** 2 + Vprime(G * Mcd / x ** 2))
    for sT_fac, lab in [(1 / np.sqrt(2), "s_T=V/sqrt2"), (1.709, "s_T=1,71V (chaleur gardee)")]:
        sT = sT_fac * V
        row = []
        for r in [1.0, 10.0, 50.0, 100.0, rd]:
            chi = quad(U1p, r, rd, limit=200)[0] + quad(U1p, rd, B, limit=200)[0]
            row.append(f"r={r:4.0f}: {chi/sT**2:5.2f}")
        print(f" r_f={rd:4.0f}, B={B:5.0f} kpc, {lab:26s} " + " ; ".join(row))
print(" ln z > 0 : etats normaux sous le potentiel chimique du condensat -> pas d'equilibre (decondensation).")
print(" Liaison minimale qui retablirait l'equilibre : eps_b >= max chi = chi(0) ; en V_f^2 :")
for rd, B in [(200.0, 700.0), (300.0, 1000.0), (600.0, 2000.0)]:
    Mcd = law_point(Mb, np.array([rd]))[2][0]
    U1p = lambda x: (G * Mb / x ** 2 + law_point(Mb, x)[0][0]) if x < rd else (G * Mcd / x ** 2 + Vprime(G * Mcd / x ** 2))
    for r0 in [0.1, 1.0, 3.0]:
        chi = quad(U1p, r0, rd, limit=400)[0] + quad(U1p, rd, B, limit=200)[0]
        print(f"   r_f={rd:4.0f}, B={B:5.0f}, depuis r={r0:4.1f} kpc : chi/m = {chi/V**2:5.2f} V_f^2 = {chi/C_KMS**2:.2e} c^2")

print("\n=== (c)-(d) Lecture D : enveloppe normale non soutenue au-dela de r_d (s_T = V/sqrt2) ===")


def envelope(rd, sT, RB, Min, rho_d, bose=True, n=4000):
    """Enveloppe isotherme hydrostatique autogravitante, z(r_d)=1 (Bose) ; renvoie r, rho, rho~ ."""
    r = np.geomspace(rd, RB, n)
    lnz = np.zeros(n); M = Min; rho = np.zeros(n); rt = np.zeros(n)
    rho_s = rho_d   # densite saturee = rho_loi(r_d)
    def dens(lz):
        z = np.exp(lz)
        if bose:
            return rho_s * polylog(1.5, z) / ZETA32, rho_s * polylog(0.5, min(z, 1 - 1e-9)) / ZETA32
        return rho_s * z, rho_s * z
    rho[0], rt[0] = dens(0.0)
    for i in range(1, n):
        dr = r[i] - r[i - 1]
        lnz[i] = lnz[i - 1] - G * M / r[i - 1] ** 2 / sT ** 2 * dr
        rho[i], rt[i] = dens(lnz[i])
        M += 4 * np.pi * r[i] ** 2 * 0.5 * (rho[i] + rho[i - 1]) * dr
    return r, rho, rt, M - Min


def min_eig(r, rt, sT, kin):
    """Plus petite valeur propre de Q (forme quadratique discretisee), nu(R_B)=0."""
    n = len(r) - 1      # inconnues nu_0..nu_{n-1} (nu_n = 0)
    A = np.zeros((n, n)); B = np.zeros((n, n))
    for i in range(n):
        dr = r[i + 1] - r[i]; rm = 0.5 * (r[i + 1] + r[i]); rtm = 0.5 * (rt[i + 1] + rt[i])
        w = sT ** 2 / (4 * np.pi * rm ** 2 * rtm) / dr      # (s^2/2) int nu'^2 ... -> 0.5*w*(nu_{i+1}-nu_i)^2
        idx = [i, i + 1]
        for a in range(2):
            for b in range(2):
                ia, ib = idx[a], idx[b]
                if ia < n and ib < n:
                    A[ia, ib] += 0.5 * w * (1 if a == b else -1)
        # -(G/2) int nu^2/r^2 : trapeze
        for j in idx:
            if j < n:
                A[j, j] -= 0.5 * G * 0.5 * dr / r[j] ** 2
                B[j, j] += 0.5 * dr / r[j] ** 2
    A[0, 0] += 0.5 * kin
    B += 1e-30 * np.eye(n)
    return eigh(A, B, eigvals_only=True, subset_by_index=[0, 0])[0]


print("Seuils analytiques (enveloppe en r^-2, Boltzmann, nu''+2nu/r^2=0) :")
k = np.sqrt(7) / 2
phi0 = np.arctan(1 / (2 * k))
print(f"  reservoir interieur mou (nu'(r_d)=0) : R_B/r_d < {np.exp((np.pi/2 - phi0)/k):.3f}")
print(f"  echange bloque (nu(r_d)=0)          : R_B/r_d < {np.exp(np.pi/k):.3f}")
for rd in [300.0]:
    q_d, rho_d, Mc_d, Vc_d = law_point(Mb, np.array([rd]))
    sT = V / np.sqrt(2)
    Min = Mb + Mc_d[0]
    for bose in [False, True]:
        lab = "Bose" if bose else "Boltzmann"
        out = []
        for x in [1.5, 2.0, 2.5, 3.0, 5.0, 10.0]:
            r, rho, rt, Menv = envelope(rd, sT, x * rd, Min, rho_d[0], bose=bose, n=1500)
            ev = [min_eig(r, rt, sT, kk) for kk in (0.0, 1e30)]
            out.append(f"R_B/r_d={x:4.1f}: M_env/M_in={Menv/Min:4.2f}, l_min(mou)={'+' if ev[0]>0 else '-'}, "
                       f"l_min(bloque)={'+' if ev[1]>0 else '-'}")
        print(f" r_d={rd:.0f} kpc, {lab}:")
        for o in out:
            print("   " + o)
    # continuite de la courbe de rotation : V_c^2 dans l'enveloppe Boltzmann autogravitante
    r, rho, rt, Menv = envelope(rd, sT, 10 * rd, Min, rho_d[0], bose=False, n=3000)
    Menc = Min + np.concatenate([[0], np.cumsum(4 * np.pi * r[1:] ** 2 * 0.5 * (rho[1:] + rho[:-1]) * np.diff(r))])
    Vc = np.sqrt(G * Menc / r)
    print(f" Enveloppe s_T=V/sqrt2 : V_c/V_f a r_d, 2r_d, 5r_d, 10r_d = " +
          ", ".join(f"{np.interp(f*rd, r, Vc)/V:.4f}" for f in [1, 2, 5, 10]))
    print(f" Loi au bord : V_c(r_d)/V_f = {Vc_d[0]/V:.4f} ; predicition 5/8 : sqrt(1+5GM_b/(8 r V^2)) = "
          f"{np.sqrt(1+5*G*Mb/(8*rd*V**2)):.4f}")
    print(f" Chaleur de l'enveloppe Boltzmann : (3/2) s_T^2 = {1.5*sT**2/V**2:.3f} V^2 par unite de masse")
