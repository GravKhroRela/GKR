"""1265 / V / Q4-Q5 : bascule galaxies/groupes/amas par la coherence, fond cosmique,
mecanique de la frontiere, rayons de la variante B (densite, rebroussement de la charge).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from lib1265 import *

out = []
def say(s=""):
    print(s); out.append(s)

# ---------- (a) bascule par la coherence dans les halos herites (NFW, s = V_c(r)/sqrt2)
say("=== (a) m_crit (eV) au-dessus duquel la charge heritee est NORMALE (D < 2,612), halo NFW, s = V_c(r)/sqrt2 ===")
say("  M200      c     r200   V200  | x=r/r200 : 0.1    0.3    0.5    1.0    2.0")
M2s = [1e11, 3e11, 1e12, 3e12, 1e13, 3e13, 1e14, 3e14, 1e15]
xs = [0.1, 0.3, 0.5, 1.0, 2.0]
mc_tab = {}
for M2 in M2s:
    R = r200(M2)
    row = []
    for x in xs:
        r = x * R
        rho = nfw_rho(M2, r)
        Vc = np.sqrt(G * nfw_M(M2, r) / r)
        mc = (degeneracy(rho, Vc / np.sqrt(2), 1.0) / ZETA32) ** 0.25
        mc_tab[(M2, x)] = mc
        row.append("%6.2f" % mc)
    say("  %.0e  %5.2f  %5.0f  %5.0f  |  " % (M2, conc(M2), R, V200(M2)) + " ".join(row))
say("Lecture : a masse m, un halo est condense a x si m < m_crit(M200, x).")
say("\nMasse de bascule M_sw(m) : plus petit M200 dont la charge est normale a x (interp. log) :")
for m in [1.0, 2.0, 2.5, 3.0, 3.5]:
    row = []
    for x in [0.1, 0.5, 1.0]:
        lm = np.log10(M2s); mcx = np.array([mc_tab[(M2, x)] for M2 in M2s])
        # mc decroit avec M
        if m < mcx.min():
            row.append("   >1e15")
        elif m > mcx.max():
            row.append("   <1e11")
        else:
            row.append("%8.1e" % 10 ** np.interp(-m, -mcx, lm))
    say("  m = %.1f eV : x=0.1 %s ; x=0.5 %s ; x=1 %s" % (m, *row))
say("Pente : D ∝ rho/(m^4 s^3), autosimilaire => M_sw ∝ m^-4 (a concentration pres).")
say("Reperes : bascule observee M500 = 5e12-1,2e13 (v27) ; amas X-COP M500 ~ 3e14-1e15 doivent etre sans loi.")

# ---------- (a') coeur force inactif par le plafond q >= a0 (loi d'aire), NFW
say("\n(a') Rayon ou le champ propre de la charge NFW atteint a0 (coeur force inactif, v27) :")
for M2 in [1e13, 1e14, 3e14, 1e15]:
    rr = np.logspace(0, 3.5, 4000)
    qq = OC / OM * G * nfw_M(M2, rr) / rr ** 2
    inside = rr[qq >= A0]
    say("  M200 = %.0e : r(q >= a0) <= %.0f kpc (r200 = %.0f)" % (M2, inside.max() if len(inside) else 0, r200(M2)))

# ---------- (b) fond cosmique : dispersion microscopique minimale pour ne PAS etre condense
say("\n=== (b) Fond : dispersion microscopique s_min pour que la charge moyenne soit non degeneree ===")
for m in [1.0, 3.0]:
    for z in [0, 10, 1100]:
        rhob = OC * RHO_CRIT * (1 + z) ** 3
        f = lambda ls: np.log(rho_sat(np.exp(ls), m) / rhob)
        s = np.exp(brentq(f, -20, 20))
        say("  m = %.0f eV, z = %5d : s_min = %.3g km/s" % (m, z, s))
say("Une charge nee froide (Affleck-Dine) a s ~ 0 : D -> infini, condensee partout [D].")

# ---------- (c) mecanique de la frontiere : deficit q_b^2/8piG contre pressions disponibles
say("\n=== (c) Frontiere a lambda asservi : deficit q_b^2/8piG (+ Pi0/2 si penalite energetique) ===")
J = 1.0  # conversion : Msun/kpc^3 (km/s)^2 -> J/m^3
conv = MSUN_KPC3 * 1e6
say("  Mb     m   r_f(F1)  q_b/a0   q^2/8piG[Pi0]  P_sat(F1)[Pi0]  P_sat/(q^2/8piG)  Pi0/2 / (q^2/8piG)")
for Mb in [1e9, 1e10, 6e10, 1e11]:
    for m in [1.0, 2.5, 3.0]:
        rf = r_frontier(Mb, m, Vf(Mb) / np.sqrt(2))
        q, rho, Mc, Vc = law_point(Mb, np.array([rf]))
        qSI = q[0] * 1e6 / KPC                 # m/s^2
        tens = qSI ** 2 / (8 * np.pi * G_SI)   # J/m^3
        Psat = (ZETA52 / ZETA32) * rho[0] * (Vf(Mb) / np.sqrt(2)) ** 2 * conv
        say("  %.0e %3.1f %7.0f  %.4f   %9.3g      %9.3g        %6.3f            %8.2f"
            % (Mb, m, rf, q[0] / A0, tens / PI0_SI, Psat / PI0_SI, Psat / tens, 0.5 * PI0_SI / tens))
say("Regime profond : q^2/8piG = rho_loi V^2/2 ; un gaz sature a temperature commune a P <= P_sat des deux cotes :")
say("le saut P_ext - P_int >= q^2/8piG est impossible a temperature commune [D]. Gaz classique ext. a s^2 = V^2/2 : marginal.")

# ---------- (d) variante B : rayons
say("\n=== (d) Variante B : bord par la densite (rho = 6,6 rho_crit, v27/1254) et par le rebroussement ===")
tu = 0.97779  # Gyr par kpc/(km/s)
H0k = H0 / 1e3            # km/s/kpc
OL = 1 - OM
t0 = 13.8 / tu
def a_of_t_grid():
    # LCDM plat : a(t)
    from scipy.integrate import quad
    def t_of_a(a):
        return quad(lambda x: 1 / (x * H0k * np.sqrt(OM / x ** 3 + OL)), 1e-8, a)[0]
    return t_of_a
t_of_a = a_of_t_grid()
T0 = t_of_a(1.0)
def r_turn(M):
    """Rayon physique de rebroussement aujourd'hui pour une coquille de masse M (Msun)."""
    ai = 1e-3
    ti = t_of_a(ai)
    Hi = H0k * np.sqrt(OM / ai ** 3 + OL)
    rho_i = RHO_M / ai ** 3
    def vel_at_T0(di):
        ri = (3 * M / (4 * np.pi * rho_i * (1 + di))) ** (1 / 3)
        vi = Hi * ri * (1 - di / 3)
        f = lambda t, y: [y[1], -G * M / y[0] ** 2 + OL * H0k ** 2 * y[0]]
        ev = lambda t, y: y[1]
        ev.terminal = True; ev.direction = -1
        sol = solve_ivp(f, [ti, T0], [ri, vi], rtol=1e-9, atol=1e-12, events=ev)
        if sol.t_events[0].size:
            return -1.0, sol.y_events[0][0][0]
        return sol.y[1, -1], sol.y[0, -1]
    lo, hi = 1e-4, 0.05
    for _ in range(60):
        mid = np.sqrt(lo * hi)
        v, r = vel_at_T0(mid)
        if v > 0:
            lo = mid
        else:
            hi = mid
    return vel_at_T0(hi)[1]
say("  T0 = %.2f Gyr (controle)" % (T0 * tu))
for Mb in [1e9, 1e10, 6e10, 1e11, 1e12]:
    V = Vf(Mb)
    rB = V / np.sqrt(4 * np.pi * G * 6.6 * RHO_CRIT)
    # rebroussement auto-coherent : M(<r) = M_b + charge de la loi prolongee (V^2 r/G)
    g = lambda lr: np.log(r_turn(Mb + V ** 2 * np.exp(lr) / G) / np.exp(lr))
    rt = np.exp(brentq(g, np.log(100), np.log(2e4), xtol=1e-4))
    # rebroussement avec la masse ΛCDM (M200 de Moster, M*=Mb) pour comparaison
    try:
        M2 = M200_of_Mstar(Mb)
        rt2 = r_turn(OM / OC * 0 + M2 * 1.0)
    except ValueError:
        M2, rt2 = np.nan, np.nan
    say("  Mb = %.0e : V_f = %5.1f ; r(rho_loi = 6,6 rho_c) = %6.0f kpc ; r_ta(loi prolongee) = %6.0f kpc ;"
        " r_ta(M200=%.1e seul) = %6.0f kpc" % (Mb, V, rB, rt, M2, rt2))

with open("v2_amas_fond_bord_out.txt", "w") as fh:
    fh.write("\n".join(out) + "\n")
