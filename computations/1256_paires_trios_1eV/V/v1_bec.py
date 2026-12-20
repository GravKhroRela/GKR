"""Q1 (1256) : côté BEC à m_p c^2 = 1 eV.
Taille de la molécule, n a^3, 1/(k_F a), p_F/(m_t c), liaison minimale, densité maximale,
régime de Leggett, températures. Sortie : v1_bec_out.txt
"""
import numpy as np, warnings
warnings.filterwarnings("ignore")
from lib1256 import *

out = []
def p(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.append(s)

p("=== (A) Contrôles ===")
p(f"E0 = {E0_eV*1e3:.4f} meV ; sqrt(24) E0 = {E0b_eV*1e3:.4f} meV")
E0_alt = (np.pi/864)**0.25 * (eps_L*(hbar*c)**3)**0.25 / eV
p(f"E0 par eps_Lambda (pi/864)^(1/4)(eps_L (hbar c)^3)^(1/4) = {E0_alt*1e3:.4f} meV (B^2 = 4 pi G eps_L, a0 = B/6)")
for x in [0.0, 1.0, 3.0]:
    mu, D, fc, res = leggett(x)
    p(f"Leggett 1/(kF a) = {x}: mu/EF = {mu:.4f}, Delta/EF = {D:.4f}, fraction condensée = {fc:.3f} (résidu {res:.1e})")
p("  attendu : unitarité 0,5906 / 0,6864 / 0,70 ; BEC mu -> -1/(kFa)^2 = -9 à 3, Delta -> sqrt(16/(3 pi kFa)) =",
  f"{np.sqrt(16*3/(3*np.pi)):.3f}")

p("\n=== (B) Longueurs : borne de Compton et taille réelle ===")
p(f"hbar/(m c) : m = 0,5 eV -> {hbarc_eVm/0.5*1e6:.3f} µm ; m = 1 eV -> {hbarc_eVm/1.0*1e6:.3f} µm")
p("Liaison possible eps_b, m_t = (m_p + eps_b)/2, a = hbar/sqrt(m_t eps_b) :")
EB = [("E0 = 0,56 meV", E0_eV), ("sqrt24 E0 = 2,7 meV", E0b_eV), ("30 meV", 0.030),
      ("0,1 m_t c^2", None), ("m_t c^2 (liaison totale)", "full")]
cases = []
for name, eb in EB:
    if eb is None:
        mt = mp_eV / 1.9; eb = 0.1 * mt
    elif eb == "full":
        mt = mp_eV; eb = mt
    else:
        mt = mt_of_eb(eb)
    a = a_scatt(mt, eb)
    cases.append((name, mt, eb, a))
    p(f"  {name:26s}: m_t = {mt:.4f} eV, eps_b = {eb*1e3:9.3f} meV, a = {a*1e6:8.3f} µm, eps_b/m_p c^2 = {eb/mp_eV:.2e}")

p("\n=== (C) Tableau par milieu (g = 2 états internes par trio) ===")
p("milieu | rho | distance entre paires | n_p a^3 (par liaison) | 1/(kF a) | pF/(m_t c) | eps_b min = 2 E_F")
for env, rho, sig in ENV:
    n = n_pairs(rho)
    d = n**(-1/3)
    kF = kF_trios(rho, g=2)
    row = []
    for name, mt, eb, a in cases:
        row.append(f"{n*a**3:.2e}/{1/(kF*a):.3g}")
    pF_mt = hbarc_eVm*kF/0.5
    EF = (hbarc_eVm*kF)**2/(2*0.5)      # non rel., m_t = 0,5 eV
    p(f"{env:20s} rho={rho:.2e} d={d*1e6:9.2f} µm | " + " | ".join(row) +
      f" | pF/m_t c = {pF_mt:.3f} | eps_min = 2E_F = {2*EF*1e3:.3g} meV")
p("(colonnes : E0, sqrt24 E0, 30 meV, 0,1 m_t c^2, liaison totale ; chaque case n_p a^3 / 1/(k_F a))")

p("\n=== (D) Densité maximale du côté BEC, 1/(k_F a) >= 1, rho_max = m_p (m_t eps_b)^(3/2)/(6 pi^2 hbar^3) x g/2 ===")
for g in [2, 20, 64]:
    s = []
    for name, mt, eb, a in cases:
        kmax = 1/a
        npmax = kmax**3/(6*np.pi**2) * g/2
        s.append(f"{name}: {npmax*kg(mp_eV):.2e}")
    p(f"g = {g:2d} : " + " ; ".join(s) + " kg/m3")
# redshift ou le fond franchit la borne
for g in [2, 64]:
    for name, mt, eb, a in cases[-2:]:
        npmax = (1/a)**3/(6*np.pi**2)*g/2
        z = (npmax*kg(mp_eV)/rho_bg0)**(1/3) - 1
        p(f"  fond : n a^3 côté BEC perdu au-dessus de z = {z:.0f} (g = {g}, {name})")

p("\n=== (E) Leggett (champ moyen, non relativiste) dans les milieux galactiques, g = 2 ===")
for env, rho, sig in ENV[2:]:
    kF = kF_trios(rho)
    s = []
    for name, mt, eb, a in cases[:3]:
        x = 1/(kF*a)
        mu, D, fc, res = leggett(x)
        s.append(f"{name}: 1/kFa={x:.3f}, mu/EF={mu:.3f}, f_c={fc:.2f}")
    p(f"{env:20s}: " + " ; ".join(s))

p("\n=== (F) Températures (paires serrées, bosons de masse m_p) ===")
for env, rho, sig in ENV[2:]:
    n = n_pairs(rho)
    TB = 3.3125*hbar**2*n**(2/3)/(kg(mp_eV)*kB)
    Tv = kg(mp_eV)*sig**2/kB
    lam = np.sqrt(2*np.pi*hbar**2/(kg(mp_eV)*kB*Tv))
    p(f"{env:20s}: T_BEC = {TB:.3g} K ; m sigma^2/kB = {Tv:.2e} K (sigma = {sig/1e3:.0f} km/s) ; n lambda_T^3 = {n*lam**3:.2e}")

open("v1_bec_out.txt", "w").write("\n".join(out) + "\n")
