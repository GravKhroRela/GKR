"""1265 / V / Q3 : frontiere de coherence D = 2.612 en fonction de m et de M_b.

Deux fermetures thermiques (bornes) :
 (F1) enveloppe-thermostat : charge virialisee classiquement, s = V_f/sqrt2 (critere de 1136) ;
 (F2) boite fermee, chaleur e V_f^2 par unite de masse gardee dans la frontiere :
      gaz normal sature uniforme, rho_n = rho_law(r_f)  =>  s_T^2 = e V^2 * 3/(1.5*Z52/Z32) = 3.90 e V^2,
      fraction normale 1/3 (profil en r^-2). On verifie ces deux nombres numeriquement.
Puis : inventaire (loi jusqu'a R contre halo herite NFW + fond), lentilles.
"""
import numpy as np
from lib1265 import *

out = []
def say(s=""):
    print(s); out.append(s)

masses = [0.3, 1.0, 2.0, 2.5, 3.0, 3.5, 5.0, 10.0]
Mbs = [1e8, 1e9, 1e10, 1e11, 1e12]

say("Controle loi : V_f(Mb=6e10) = %.1f km/s ; q/a0 a gb/a0=1e-3 : %.4f (sqrt = %.4f)"
    % (Vf(6e10), q_of_gb(1e-3 * A0)[0] / A0, np.sqrt(1e-3)))
q, rho, Mc, Vc = law_point(1e9, np.array([300.0]))
say("Controle 1136 : Mb=1e9, r=300 kpc : rho_law = %.3g Msun/kpc^3 (1136 : 8,0e2), "
    "m_crit(s=V_f/sqrt2) = %.2f eV (1136 : 4,59)"
    % (rho[0], (degeneracy(rho[0], Vf(1e9) / np.sqrt(2), 1.0) / ZETA32) ** 0.25))

# ---- F2 : constante de fermeture, verification numerique
r = np.linspace(1e-3, 1.0, 200001)
rho_prof = 1 / r ** 2               # unites arbitraires, frontiere a r=1
M = np.trapezoid(4 * np.pi * r ** 2 * rho_prof, r)
Vn = 4 * np.pi / 3
fn = 1.0 * Vn / M
cst = 1 / (1.5 * (ZETA52 / ZETA32) * fn)   # s^2 = cst * e * V^2  (V^2 = G M/r = M/(4 pi) avec G rho = 1/(4 pi r^2) ...)
# verification explicite : heat = e V^2 M ; normal energy = 1.5*(Z52/Z32)*rho_n*s^2*Vn
# avec rho_law = V^2/(4 pi G r^2) et M = V^2 R / G : rapport independant de V,G
say("\nF2 : fraction normale dans la frontiere = %.4f (1/3 attendu) ; s_T^2 = %.3f e V^2" % (fn, cst))

say("\n=== Q3-a  Rayon de la frontiere de coherence r_f (kpc), F1 : s = V_f/sqrt2 ===")
say("m(eV)  " + "  ".join("Mb=%.0e" % x for x in Mbs))
tabF1 = {}
for m in masses:
    row = []
    for Mb in Mbs:
        rf = r_frontier(Mb, m, Vf(Mb) / np.sqrt(2))
        tabF1[(m, Mb)] = rf
        row.append("%9.0f" % rf if np.isfinite(rf) else "    >1e5")
    say("%5.1f  " % m + "  ".join(row))
say("Loi d'echelle attendue (regime profond) : r_f ∝ m^-2 V_f^-1/2 ∝ m^-2 M_b^-1/8")

for e in [0.008, 0.1, 0.75]:
    sfac = np.sqrt(cst * e)
    say("\n=== Q3-b  r_f (kpc), F2 boite fermee, e = %.3f  (s_T = %.3f V_f) ===" % (e, sfac))
    say("m(eV)  " + "  ".join("Mb=%.0e" % x for x in Mbs))
    for m in masses:
        row = []
        for Mb in Mbs:
            rf = r_frontier(Mb, m, sfac * Vf(Mb))
            row.append("%9.0f" % rf if np.isfinite(rf) else "    >1e5")
        say("%5.1f  " % m + "  ".join(row))

# ---- Inventaire : charge requise par la loi jusqu'a R contre halo herite
say("\n=== Q3-c  Inventaire : M_c,loi(<R) / M_dispo(<R) ===")
say("M_dispo = f_c [M_NFW(<R) + (4pi/3) R^3 rho_m]  (f_c = Omega_c/Omega_m = %.2f ; "
    "Moster 2013 et Dutton-Maccio 2014 de memoire ; M_* = M_b, puis M_* = M_b/2)" % (OC / OM))
say("  Mb       M200(M*=Mb)  r200   | R=0.1  0.18  0.3   0.6   1.0 Mpc | idem M*=Mb/2")
for Mb in [1e9, 1e10, 6e10, 1e11, 3e11]:
    res = []
    for fstar in [1.0, 0.5]:
        try:
            M2 = M200_of_Mstar(fstar * Mb)
        except ValueError:
            M2 = np.nan
        rr = []
        for R in [100, 180, 300, 600, 1000]:
            Mlaw = law_point(Mb, np.array([float(R)]))[2][0]
            Mav = OC / OM * (nfw_M(M2, R) + 4 * np.pi / 3 * R ** 3 * RHO_M)
            rr.append(Mlaw / Mav)
        res.append((M2, rr))
    say("%.0e  %.2e  %5.0f   | " % (Mb, res[0][0], r200(res[0][0]))
        + " ".join("%5.2f" % x for x in res[0][1]) + " | "
        + " ".join("%5.2f" % x for x in res[1][1]))
say("Note : NFW prolonge au-dela de r200 + fond moyen : borne grossiere du terme a deux halos [Ca].")

# ---- SPARC : fraction des points ou la loi n'est pas portee (s = V_flat/sqrt2), recette 1136
import os
SP = "/home/claude/depot_gkr/data/sparc"
def read_table():
    tab = {}
    with open(os.path.join(SP, "SPARC_Lelli2016c.mrt")) as fh:
        lines = fh.readlines()
    for ln in lines[98:]:
        f = ln.split()
        if len(f) < 18 or ln.startswith("-"):
            continue
        tab[f[0]] = dict(inc=float(f[5]), vflat=float(f[15]), Q=int(f[17]))
    return tab
tab = read_table()
R_, RHO_, SIG_ = [], [], []
for name, info in sorted(tab.items()):
    if info["Q"] > 2 or info["inc"] < 30:
        continue
    d = np.loadtxt(os.path.join(SP, "rotmod", name + "_rotmod.dat"))
    rr, vobs, vg, vd, vb = d[:, 0], d[:, 1], d[:, 3], d[:, 4], d[:, 5]
    gb = (vg * np.abs(vg) + 0.5 * vd * np.abs(vd) + 0.7 * vb * np.abs(vb)) / rr
    qq = q_of_gb(gb)
    ok = qq > 0
    if ok.sum() < 2:
        continue
    lnq = np.log(np.where(ok, qq, np.nan))
    s = np.gradient(lnq, np.log(rr))
    rh = qq / (4 * np.pi * G * rr) * (2 + s)
    vfl = info["vflat"] if info["vflat"] > 0 else np.nanmax(vobs[-3:])
    for i in range(len(rr)):
        if ok[i] and np.isfinite(rh[i]) and rh[i] > 0:
            R_.append(rr[i]); RHO_.append(rh[i]); SIG_.append(vfl / np.sqrt(2))
RHO_ = np.array(RHO_); SIG_ = np.array(SIG_)
say("\n=== Q3-d  SPARC (%d points, Q<=2, i>=30) : part des points ou D_loi < 2,612 (F1) ===" % len(RHO_))
for m in [1.0, 1.8, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 10.0]:
    D = degeneracy(RHO_, SIG_, m)
    say("  m = %4.1f eV : %.4f" % (m, np.mean(D < ZETA32)))

with open("v1_frontiere_out.txt", "w") as fh:
    fh.write("\n".join(out) + "\n")
