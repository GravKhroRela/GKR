"""Q2 - is the trio pair on the BEC side?  Leggett crossover, GKR densities, Pauli pressure, Compton bound.

Units SI.  Trio mass m_t = (m_p + eps_b)/2 ; pairs of density n_p = rho/m_p ; trio gas density 2 n_p over g internal states.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import fsolve, brentq
from lib1241 import *

out = []
P = out.append

# (A) the meV scale of the v27 annex
E0 = (A0**2 * HBAR**3 * C**3 / (96 * G)) ** 0.25 / EV
E0b = (np.pi / 864 * EPS_L * HBARC**3) ** 0.25 / EV
P("(A) scale of the trio pair (pepites p.3, as extracted): E0 = (a0^2 hbar^3 c^3 / 96 G)^(1/4)")
P(f"   E0 = {E0*1e3:.4f} meV ; same as (pi/864)^(1/4) (eps_L (hbar c)^3)^(1/4) = {E0b*1e3:.4f} meV")
P(f"   (eps_L (hbar c)^3)^(1/4) = {(EPS_L*HBARC**3)**0.25/EV*1e3:.3f} meV (vacuum-energy scale) ; sqrt(24) E0 = {np.sqrt(24)*E0*1e3:.4f} meV (carrier threshold)")

# (B) Leggett mean-field crossover at T = 0 (units hbar = 2m = kF = EF = 1)
def _ints(mu, D):
    """gap integral (2/pi) int (1 - k^2/E) dk, number integral int k^2 (1 - xi/E) dk, condensate integral int k^2/E^2 dk,
    on [0, K] plus analytic large-k tails"""
    K = 60.0 * max(1.0, np.sqrt(abs(mu)), np.sqrt(D))
    E = lambda k: np.sqrt((k * k - mu) ** 2 + D * D)
    pts = [np.sqrt(max(mu, 0.0))] if mu > 0 else None
    gi = quad(lambda k: 1 - k * k / E(k), 0, K, points=pts, limit=800, epsabs=1e-13)[0] - mu / K
    ni = quad(lambda k: k * k * (1 - (k * k - mu) / E(k)), 0, K, points=pts, limit=800, epsabs=1e-13)[0] + D * D / (2 * K)
    ci = quad(lambda k: k * k / E(k) ** 2, 0, K, points=pts, limit=800, epsabs=1e-13)[0] + 1 / K
    return (2 / np.pi) * gi, ni, ci

def eqs(x, inv_kfa):
    mu, D = x
    gi, ni, _ = _ints(mu, abs(D))
    return [gi - inv_kfa, ni - 2 / 3]   # n = kF^3/(3 pi^2) with hbar = 2m = kF = 1

def solve(inv_kfa, guess):
    mu, D = fsolve(eqs, guess, args=(inv_kfa,), xtol=1e-12)
    D = abs(D)
    _, _, ci = _ints(mu, D)
    n0 = 0.75 * D * D * ci                 # condensed pairs / (n/2)  (Salasnich et al. 2005)
    return mu, D, n0

P("\n(B) Leggett mean-field crossover, T = 0: mu/E_F, Delta/E_F, condensed fraction of pairs")
guess = [0.99, 0.01]
rows = []
for x in [-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 3.0]:
    if x < -1.2:
        g0 = [1.0, 8 / np.e**2 * np.exp(np.pi * x / 2)]
    elif x > 1.5:
        g0 = [-x * x, np.sqrt(16 / (3 * np.pi) * x)]
    else:
        g0 = guess
    mu, D, n0 = solve(x, g0)
    guess = [mu, D]
    bec_mu = -x * x
    bec_D = np.sqrt(16 * x / (3 * np.pi)) if x > 0 else np.nan
    P(f"   1/(kF a)={x:5.2f}  mu={mu: .4f}  Delta={D:.4f}  n0/(n/2)={n0:.4f}   BEC limits: mu->-1/(kFa)^2={bec_mu: .3f}, Delta->sqrt(16/(3pi kFa))={bec_D:.3f}")
P("   check at unitarity (literature, MF): mu = 0.59 E_F, Delta = 0.68 E_F ; measured Bertsch xi = 0.37")

# (C) GKR numbers
P("\n(C) trio pairs at GKR charge densities (a_s from E_b = hbar^2/(m_t a_s^2), zero range)")
P("    columns: n_p [m^-3], spacing n_p^-1/3 [um], a_s [um], n_p a_s^3, 1/(kF a_s) (g=2 | g=20), hbar c kF/(m_t c^2) (g=2), E_F^NR/eps_b (g=2)")
for m in M_WINDOW:
    for eb in [EPS_P, E_CARRIER]:
        mt = (m + eb) / 2
        a = a_scatt(mt, eb)
        P(f"  m_p = {m*1e3:4.1f} meV, eps_b = {eb*1e3:4.2f} meV, m_t = {mt*1e3:5.2f} meV, a_s = {a*1e6:7.1f} um, hbar/(m_t c) = {HBARC/(mt*EV)*1e6:5.1f} um")
        for name, rho, sig in SITES:
            n = rho / kg(m)
            k2, k20 = kF(n, 2), kF(n, 20)
            EF = (HBAR * k2) ** 2 / (2 * kg(mt)) / EV
            P(f"     {name:38s} n_p={n:9.2e} d={n**(-1/3)*1e6:8.2f} n a^3={n*a**3:9.2e} 1/kFa={1/(k2*a):8.2e} | {1/(k20*a):8.2e}  pF c/m_t c^2={HBARC*k2/(mt*EV):8.2e}  E_F/eps_b={EF/eb:8.2e}")

# (D) Compton bound: largest density where a BEC (tight-molecule) side is possible at all
P("\n(D) Compton bound: a_s >= hbar/(m_t c) (binding <= rest energy). Largest pair density with 1/(kF a_s) >= 1 (or >= 0.3)")
for m in M_WINDOW:
    mt = m / 2
    amin = HBARC / (mt * EV)
    for target in [1.0, 0.3]:
        # 1/(kF a) = target -> kF = 1/(target a)
        k = 1 / (target * amin)
        n_p = k**3 * 2 / (6 * np.pi**2 * 2)  # g = 2: kF^3 = 6 pi^2 n_p
        rho = n_p * kg(m)
        P(f"   m_p={m*1e3:4.1f} meV (m_t = m_p/2): rho_max(1/kFa >= {target}) = {rho:.2e} kg/m^3 ; cosmic mean {RHOBAR:.2e} ; MW r_ex {SITES[1][1]:.2e} ; dwarf centre {SITES[4][1]:.2e}")
P("   -> even with a binding equal to the rest energy, tight molecules are impossible above ~1e-26 kg/m^3")

# (E) Pauli pressure of the trios (ideal degenerate, exact relativistic) vs gravitational support rho sigma^2
P("\n(E) Pauli pressure of the trio gas (ideal, T = 0, relativistic) compared with rho sigma^2; and phase-space maximum")
for m in [6e-3, 12e-3]:
    mt = (m + EPS_P) / 2
    for g in [2, 20, 64]:
        for name, rho, sig in SITES[1:]:
            n_p = rho / kg(m)
            Pf = fermi_pressure(2 * n_p / g, mt, g)
            # largest fermion density with |v| <= v_esc ~ 2 sigma (filled sphere p <= m_t v)
            v = 2 * sig
            nmax = g * (kg(mt) * v / HBAR) ** 3 / (6 * np.pi**2)
            rho_max = nmax / 2 * kg(m)
            P(f"   m_p={m*1e3:4.1f} meV g={g:2d} {name:38s} P_F/(rho sigma^2) = {Pf/(rho*sig**2):9.2e}   rho_max(Pauli, v<2sigma)/rho = {rho_max/rho:9.2e}")

# (F) what trio mass would allow the BEC side at a dwarf centre?
P("\n(F) trio mass needed for tight molecules (1/(kF a_s) >= 1, a_s >= hbar/(m_t c)) at given density, pair mass free")
for name, rho, sig in [SITES[1], SITES[3], SITES[4]]:
    f = lambda mt: (1 / (kF(rho / kg(2 * mt), 2) * HBARC / (mt * EV))) - 1.0
    mt = brentq(f, 1e-4, 1e3)
    P(f"   {name:38s} m_t >= {mt:.3f} eV with eps_b ~ m_t c^2 (relativistic binding) ; pair mass then ~ m_t, not 6-12 meV")
    # with non-relativistic binding eps_b = 0.1 m_t: a = hbar/(m_t c sqrt(0.1))
    f2 = lambda mt: (1 / (kF(rho / kg(2 * mt), 2) * HBARC / (mt * EV) / np.sqrt(0.1))) - 1.0
    mt2 = brentq(f2, 1e-4, 1e3)
    P(f"   {'':38s} m_t >= {mt2:.3f} eV with eps_b = 0.1 m_t c^2")
P("   For a 6-12 meV pair built of heavier trios: eps_b = 2 m_t c^2 - m_p c^2 ~ 2 m_t c^2 (99 %): a relativistic bound state")

# (G) temperatures and cosmic background
P("\n(G) condensation temperature (ideal BEC of pairs) vs the 'temperature' m sigma^2 of the charge; trio Fermi velocity in the background")
for m in [6e-3, 12e-3]:
    for name, rho, sig in SITES[1:]:
        n = rho / kg(m)
        Tbec = 2 * np.pi * HBAR**2 / (kg(m) * KB) * (n / 2.612) ** (2 / 3)
        Tch = kg(m) * sig**2 / KB
        lam = 2 * np.pi * HBAR / (kg(m) * sig)
        P(f"   m={m*1e3:4.1f} meV {name:38s} T_BEC={Tbec:9.2e} K  m sigma^2/k_B={Tch:9.2e} K  n lambda_dB^3={n*lam**3:9.2e}")
    n = RHOBAR / kg(m)
    mt = (m + EPS_P) / 2
    k2 = kF(n, 2)
    pF = HBAR * k2
    vF = pF * C / np.sqrt(pF**2 + (kg(mt) * C) ** 2)
    P(f"   m={m*1e3:4.1f} meV cosmic mean today: n_p = {n:.2e} m^-3 ; unpaired trio Fermi velocity v_F/c = {vF/C:.3f} (g=2)")
P("   equation of state of the trio Fermi sea (ideal lower bound on kinetic pressure) in the background (unpaired or overlapping trios)")
for m in [6e-3, 12e-3]:
    mt = (m + EPS_P) / 2
    for z in [0, 10, 1100]:
        rho = RHOBAR * (1 + z) ** 3
        n_p = rho / kg(m)
        Pf = fermi_pressure(2 * n_p / 2, mt, 2)
        Ek = fermi_kinetic_energy(2 * n_p / 2, mt, 2)
        P(f"   m={m*1e3:4.1f} meV  z={z:5d}  E_kin/(rho c^2) = {Ek/(rho*C**2):8.3f}   w = P/(rho c^2 + E_kin) = {Pf/(rho*C**2+Ek):.3f}   (cold dust: w ~ 0 ; radiation 1/3)")
P(f"   pair dissociation temperature eps_p/k_B = {EPS_P*EV/KB:.2f} K")

open(__file__.replace('.py', '_out.txt'), 'w').write("\n".join(out) + "\n")
print("\n".join(out))
