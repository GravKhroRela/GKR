"""1269 / V -- Q3 et Q4 : amas, groupes, Groupe local, Grande Ourse, binaires larges.
Critere : la loi vaut la ou la charge est condensee (D >= 2,612) et a rebrousse chemin, hors des regions ou
son champ propre atteint a0 (potentiel infini au-dela de a0). Halos NFW (Dutton-Maccio, de memoire),
s = V_c(r)/sqrt2, charge = f_c * NFW (f_c = Omega_c/Omega_m).
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1269/V')
import numpy as np
from scipy.optimize import brentq
from lib1269 import *

OUT = '/home/claude/gkr/dossier_1269/V/v3_amas_systemes_out.txt'
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

FC = OC / OM


def D_nfw(M2, x, m_ev):
    R = r200(M2); r = x * R
    rho = FC * nfw_rho(M2, r)
    s = np.sqrt(G * nfw_M(M2, r) / r) / np.sqrt(2)
    return degeneracy(rho, s, m_ev)


def x_cond(M2, m_ev):
    """plus grand x ou D = 2,612 (D decroit avec x)."""
    f = lambda lx: np.log(D_nfw(M2, np.exp(lx), m_ev) / ZETA32)
    a, b = np.log(1e-3), np.log(3.0)
    if f(a) < 0:
        return 0.0
    if f(b) > 0:
        return np.inf
    return np.exp(brentq(f, a, b))


def r_qa0(M2):
    """rayon ou le champ propre de la charge FC*G M_NFW/r^2 = a0 (le plus grand)."""
    rs = np.logspace(-0.5, 3.6, 2000)
    q = FC * G * nfw_M(M2, rs) / rs ** 2
    w = np.where(q >= A0)[0]
    return rs[w[-1]] if len(w) else 0.0


P('(a) Masse de bascule M_sw(m) : plus petit M200 dont la charge est normale a x = r/r200')
Ms = np.logspace(11, 15.5, 400)
for m_ev in (2.0, 2.5, 3.0, 3.5):
    line = []
    for x in (0.1, 0.3, 0.5, 1.0):
        Dv = np.array([D_nfw(M, x, m_ev) for M in Ms])
        w = np.where(Dv < ZETA32)[0]
        line.append(f'x={x}: {Ms[w[0]]:.2g}' if len(w) else f'x={x}: >3e15')
    P(f'  m = {m_ev} eV : ' + ' ; '.join(line))
P('  controle loi d\'echelle : M_sw(x=1) * m^4 doit etre ~ constant')

P('\n(b) Coeurs de groupes et d\'amas : r(q >= a0) et rayon condense r_c (kpc) ; coquille ou la loi s\'appliquerait')
P('     M200     r200  r(q>=a0) | r_c(2,5 eV) r_c(3 eV) | M_loi/M_NFW dans la coquille (3 eV) a r = 0,1 / 0,2 / 0,3 r200')
for M2 in (3e12, 1e13, 3e13, 1e14, 3e14, 1e15):
    R = r200(M2); ra = r_qa0(M2)
    xc25, xc3 = x_cond(M2, 2.5), x_cond(M2, 3.0)
    rat = []
    for x in (0.1, 0.2, 0.3):
        r = x * R
        Mt = nfw_M(M2, r)
        Mb = 0.15 * Mt    # baryons ~ f_b * total (grossier)
        gl = g_law(G * Mb / r ** 2)
        rat.append(float(np.ravel(gl)[0] * r ** 2 / G / Mt))
    P(f'  {M2:.0e}  {R:5.0f}  {ra:6.0f}   |  {xc25*R:7.0f}     {xc3*R:7.0f}   |  ' + '  '.join(f'{x:.2f}' for x in rat))
P('  (M_loi = masse dynamique que donnerait la loi avec des baryons = 0,15 M_NFW ; < 1 : la loi manque de masse)')

# poussee sur une coquille condensee sur-chargee
P('\n    Coquille 1e14 a 100 kpc : charge reelle contre charge de la loi')
M2 = 1e14; r = 100.0
qreal = FC * G * nfw_M(M2, r) / r ** 2
gb = 0.15 * G * nfw_M(M2, r) / r ** 2
xr = qreal / A0
P(f'    q_reel/a0 = {xr:.2f} ; V\'(q_reel)/a0 = {Vp(xr):.2f} ; g_b/a0 = {gb/A0:.2f} ; '
  f'acceleration nette vers l\'exterieur ~ {(Vp(xr)*A0-gb)/A0:.2f} a0 ; temps de vidange ~ '
  f'{np.sqrt(2*r/((Vp(xr)*A0-gb)))/KMS_KPC_GYR*1e3:.0f} Myr')

P('\n(c) Groupe local et Grande Ourse : la charge entre galaxies est-elle condensee ?')
for m_ev in (2.5, 3.0):
    vMW, vM31 = 200.0, 230.0
    d = 780.0
    rho = vMW ** 2 / (4 * np.pi * G * (d / 2) ** 2) + vM31 ** 2 / (4 * np.pi * G * (d / 2) ** 2)
    for s in (100.0, 150.0):
        P(f'  m = {m_ev} eV, point median Voie lactee-M31 (390 kpc de chacune, densites de la loi additionnees), '
          f's = {s:.0f} km/s : D = {degeneracy(rho, s, m_ev):.1f}')
    P(f'     r_f(Voie lactee, V=200) = {r_front_deep(vMW, m_ev):.0f} kpc ; r_f(M31, V=230) = {r_front_deep(vM31, m_ev):.0f} kpc')
    Mg, Rv, sg = 4.4e13, 880.0, 148.0
    rho_g = FC * Mg / (4 * np.pi / 3 * Rv ** 3)
    P(f'  m = {m_ev} eV, Grande Ourse (4,4e13 Msun, R_vir 880 kpc, sigma 148 km/s ; Tully 1996 via Karachentsev 2013) : '
      f'densite moyenne de charge {rho_g:.3g} Msun/kpc^3, D = {degeneracy(rho_g, sg, m_ev):.1f}')

P('\n(d) Binaires larges et amas globulaires : fraction de la reponse de la charge de l\'hote (omega r_h / V)^2')
for lab, rh_pc, V in (('binaire large 0,1 pc, 30 km/s', 0.1, 30.0), ('binaire large 0,03 pc, 30 km/s', 0.03, 30.0),
                      ('Pal 14, r_h 25 pc, 200 km/s', 25.0, 200.0)):
    for Tg in (0.1, 5.0):
        om = 2 * np.pi / (Tg * 3.156e16)
        P(f'  {lab}, periode de la charge {Tg} Gyr : {(om*rh_pc*3.0857e16/(V*1e3))**2:.1e}')

P('\n(e) Amas de la Balle (masses de memoire : principal ~1,5e15, sous-amas ~1,5e14 Msun)')
for M2 in (1.5e14, 1.5e15):
    P(f'  M200 = {M2:.1e} : r(q>=a0) = {r_qa0(M2):.0f} kpc ; r_c(2,5 eV) = {x_cond(M2,2.5)*r200(M2):.0f} ; '
      f'r_c(3 eV) = {x_cond(M2,3.0)*r200(M2):.0f} kpc')
open(OUT, 'w').write('\n'.join(out) + '\n')
