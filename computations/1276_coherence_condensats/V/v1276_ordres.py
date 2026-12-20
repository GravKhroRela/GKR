# v1276_ordres.py -- V, dossier 1276 : ordres de grandeur et trois cas
# Autonome. Sortie : V/v1276_ordres_out.txt
import numpy as np
OUT = "/home/claude/dossiers/1276_coherence_condensats/V/v1276_ordres_out.txt"
L = []
def p(*a):
    s = " ".join(str(x) for x in a); L.append(s); print(s)

G = 6.674e-11; hbar = 1.054572e-34; c = 2.99792458e8; eV = 1.602177e-19
kpc = 3.0857e19; Msun = 1.989e30; kms = 1e3; Gyr = 3.156e16
H0 = 70e3 / 3.0857e22; rho_crit = 3 * H0**2 / (8 * np.pi * G)
kappa = 0.1 * kpc**2
tH = 13.8 * Gyr

def rho_s(V, r):            # densite soutenue, regime profond
    return V**2 / (4 * np.pi * G * r**2)
def cs(rho):                # c_s^2 = 4 pi G kappa rho  (= g_c n / m)
    return np.sqrt(4 * np.pi * G * kappa * rho)
def xi(m, rho):             # longueur de cicatrisation hbar / (sqrt2 m c_s)
    return hbar / (np.sqrt(2) * m * cs(rho))
def rf(V):                  # frontiere de coherence, interpolation r_f ~ 780 (V/50)^-1/2 kpc (forme V)
    return 780 * kpc * (V / (50 * kms))**-0.497

p("rho_crit = %.3e kg/m3" % rho_crit)
for mc2 in (3.0, 2.5):
    m = mc2 * eV / c**2
    p("\n================ mc2 = %.1f eV ; hbar/m = %.4e m2/s ; a = G kappa m^3/hbar^2 = %.2e m" %
      (mc2, hbar / m, G * kappa * m**3 / hbar**2))
    a = G * kappa * m**3 / hbar**2
    p("sigma/m = 8 pi a^2 / m = %.2e cm2/g" % (8 * np.pi * a**2 / m * 10))
    # --- Q1 : profils
    p("\nQ1  V_f=230 km/s (Voie lactee) : r, rho_s, rho/rho_c, c_s, xi_h, lambda_dB=hbar/(m V), libre parcours, v_c")
    V = 230 * kms
    for r_k in (1, 3, 10, 50, 100, 390):
        r = r_k * kpc; rho = rho_s(V, r); c_ = cs(rho)
        omega0 = np.sqrt(4 * np.pi * G * rho)           # V'' ~ 1 (hypothese)
        vc = np.sqrt(c_**2 + hbar * omega0 / m)         # Landau avec gap
        lam_mfp = 1 / (rho * 8 * np.pi * a**2 / m)
        p("  r=%4d kpc rho=%.2e kg/m3 (%.1f rho_c) c_s=%.3g km/s xi=%.2e m  hbar/(mV)=%.2e m  mfp=%.3g km  v_c,Landau=%.3g km/s  (hbar w0/m)/c_s^2=%.1e" %
          (r_k, rho, rho / rho_crit, c_ / kms, xi(m, rho), hbar / (m * V), lam_mfp / 1e3, vc / kms, hbar * omega0 / m / c_**2))
    # vitesse critique de nucleation de tourbillon sur R ~ 10 kpc
    R = 10 * kpc
    p("  v_c tourbillon ~ (hbar/mR) ln(R/xi) a 10 kpc = %.2e m/s" % (hbar / (m * R) * np.log(R / xi(m, rho_s(V, R)))))
    # --- Q2 : trois cas
    cases = {
      "a_VL_M31": dict(V1=230, V2=250, D=780, vrel=110, rbr=390, Rbr=(100, 300), Lbr=(200, 780)),
      "b_GrandeOurse": dict(V1=250, V2=50, D=400, vrel=150, rbr=200, Rbr=(50, 200), Lbr=(100, 400)),
      "c_GrandNuage": dict(V1=230, V2=90, D=50, vrel=320, rbr=50, Rbr=(10, 20), Lbr=(20, 50)),
    }
    p("\nQ2  trois cas")
    for name, d in cases.items():
        V1, V2 = d["V1"] * kms, d["V2"] * kms; D = d["D"] * kpc; vrel = d["vrel"] * kms
        # densite au pont / au lieu : somme des deux densites soutenues au point d'egalite
        # point d'egalite (Apollonius sur l'axe) : V1/r1 = V2/r2, r1+r2 = D
        r1 = D * V1 / (V1 + V2); r2 = D - r1
        rho_eq = rho_s(V1, r1) + rho_s(V2, r2)
        if name == "c_GrandNuage":
            rho_eq = rho_s(V1, D)   # densite de l'hote au lieu du satellite
        c_ = cs(rho_eq)
        # Delta mu / m : trois estimations
        dmu_V = 0.7 * abs(V1**2 - V2**2)                # difference des marches au bord
        dmu_K = 0.5 * vrel**2                           # galileen : mouvement relatif
        if name == "c_GrandNuage":
            dmu_P = V1**2 * np.log(rf(V1) / D)          # Phi_VL(r_f) - Phi_VL(50 kpc)
        else:
            dmu_P = 13 * abs(V1**2 - V2**2)             # majorant : marche centrale
        dmus = np.array([dmu_V, dmu_K, dmu_P])
        p("\n [%s]  rho_lieu=%.2e kg/m3 (%.1f rho_c)  c_s=%.3g km/s  xi=%.2e m" % (name, rho_eq, rho_eq / rho_crit, c_ / kms, xi(m, rho_eq)))
        p("   v_rel/v_c = %.0f" % (vrel / c_))
        p("   Delta mu/m (0.7 dV^2, v^2/2, majorant) = %s (km/s)^2" % np.array2string(dmus / kms**2, precision=3))
        p("   Delta mu/hbar = %s s^-1 ; hbar/Delta mu = %s s" % (np.array2string(m * dmus / hbar, precision=2),
                                                                   np.array2string(hbar / (m * dmus), precision=2)))
        # Josephson
        n = rho_eq / m
        M1 = V1**2 * rf(V1) / G; N1 = M1 / m
        M2 = V2**2 * rf(V2) / G
        for Rb in d["Rbr"]:
            for Lb in d["Lbr"]:
                A = np.pi * (Rb * kpc)**2; Lm = Lb * kpc
                EJ = hbar**2 / m * n * A / Lm
                eJ = EJ / N1
                Ic_J = m * EJ / hbar                     # courant critique Josephson (kg/s)
                Imax = rho_eq * A * c_                   # courant hydrodynamique max (v < c_s)
                dmu = dmus[0]
                dM = M2 * dmu / max(V2**2, 1)            # masse a transferer (c ~ 1)
                p("   pont R=%3d kpc L=%3d kpc : E_J=%.2e J = %.2e eV ; E_J/|dmu|=%.1e ; E_J/N=%.1e J ; (E_J/N)/|dmu|=%.1e ; I_J=%.1e kg/s ; I_max=%.2e Msun/an ; t_eq=%.1e t_H" %
                  (Rb, Lb, EJ, EJ / eV, EJ / (m * dmu), eJ, eJ / (m * dmu), Ic_J, Imax / Msun * 3.156e7, dM / Imax / tH))
        p("   masses de condensat (V^2 r_f/G) : M1=%.2e Msun (r_f=%.0f kpc), M2=%.2e Msun (r_f=%.0f kpc)" %
          (M1 / Msun, rf(V1) / kpc, M2 / Msun, rf(V2) / kpc))

# --- Q4 : rayons de domination (densites soutenues, isothermes)
p("\nQ4  rayons de domination (rho_1(r1) = rho_2(r2) <=> V1/r1 = V2/r2 ; sphere d'Apollonius)")
for name, V1, V2, D in (("VL/M31", 230, 250, 780), ("VL/Grand Nuage", 230, 90, 50), ("M31/M33", 250, 120, 200),
                        ("membre GO 250/50", 250, 50, 200), ("membre GO 150/150", 150, 150, 200)):
    k = V2 / V1
    r_axis = D * k / (1 + k)
    Rapo = D * k / abs(1 - k**2) if k != 1 else np.inf
    p("  %-18s k=V2/V1=%.2f : rayon sur l'axe vers l'hote = %.1f kpc ; rayon de la sphere = %s kpc" %
      (name, k, r_axis, "inf (plan)" if not np.isfinite(Rapo) else "%.1f" % Rapo))
# Jacobi du Grand Nuage
Gk = 4.301e-6
Mvl50 = 230**2 * 50 / Gk
for ML in (1.4e11, 1.0e11):
    p("  Jacobi Grand Nuage M=%.1e : r_J = %.1f kpc (M_VL(<50)=%.2e)" % (ML, 50 * (ML / (3 * Mvl50))**(1 / 3), Mvl50))
p("  Grand Nuage isotherme V=90 : rayon contenant 1.4e11 Msun = %.0f kpc" % (1.4e11 * Gk / 90**2))
# pression dynamique (si collisionnel)
k2 = (90 / 320)**2
p("  equilibre de pression dynamique rho_L V_L^2 = rho_VL v^2 : r = 50*(90/230)*(90/320) = %.1f kpc ; masse isotherme dedans = %.2e Msun" %
  (50 * 90 / 230 * 90 / 320, 90**2 * 50 * 90 / 230 * 90 / 320 / Gk))
# criticite par l'hote seul
for V, nm in ((230, "VL"), (250, "M31")):
    r66 = np.sqrt(rho_s(V * kms, 1.0) / (6.6 * rho_crit)) / kpc
    p("  %s seule : rho_s > 6.6 rho_c jusqu'a r = %.0f kpc ; r_f(interp) = %.0f kpc" % (nm, r66, rf(V * kms) / kpc))

open(OUT, "w").write("\n".join(L) + "\n")
