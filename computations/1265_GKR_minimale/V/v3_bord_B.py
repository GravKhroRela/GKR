"""1265 / V : contrainte au bord kinematique (variante B, rebroussement) pour l'architecture A'+B.
Charge soutenue = condensat jusqu'a r_f (F1) ; au-dela enveloppe normale isotherme s = V/sqrt2.
Au bord du vide polarisable (r_ta), deficit q_c^2/8piG avec q_c = G M_cond / r^2, compare a la pression
de l'enveloppe rho_env s^2 (rho_env = V^2/(4 pi G r^2)) et a Pi0.
"""
import numpy as np
from lib1265 import *

out = []
def say(s=""):
    print(s); out.append(s)

rta = {1e9: 679, 1e10: 1208, 6e10: 1892, 1e11: 2151}   # v2 (d), loi prolongee
conv = MSUN_KPC3 * 1e6
say("Mb     m   r_f   r_ta  q_c(r_ta)/a0  def[Pi0]  P_env[Pi0]  P_env/def")
for Mb, rt in rta.items():
    for m in [2.5, 3.0]:
        V = Vf(Mb)
        rf = r_frontier(Mb, m, V / np.sqrt(2))
        Mcond = law_point(Mb, np.array([rf]))[2][0]
        qc = G * Mcond / rt ** 2
        qSI = qc * 1e6 / KPC
        de = qSI ** 2 / (8 * np.pi * G_SI)
        Penv = V ** 2 / (4 * np.pi * G * rt ** 2) * V ** 2 / 2 * conv
        say("%.0e %3.1f %5.0f %5.0f   %.2e    %.2e   %.2e    %6.1f"
            % (Mb, m, rf, rt, qc / A0, de / PI0_SI, Penv / PI0_SI, Penv / de))
say("Le deficit au bord cinematique est porte par une perturbation de pression de l'enveloppe "
    "de l'ordre de def/P_env [Ca].")

# recul du front a lambda asservi (variante A pure) : vitesse chasse-neige (deficit/rho)^1/2
say("\nVariante A pure : vitesse de recul (q^2/8piG / rho_f)^1/2 = V/sqrt2 en regime profond :")
for Mb in [1e9, 1e10, 6e10, 1e11]:
    m = 3.0
    V = Vf(Mb)
    rf = r_frontier(Mb, m, V / np.sqrt(2))
    q, rho, Mc, Vc = law_point(Mb, np.array([rf]))
    v = np.sqrt(q[0] ** 2 / (8 * np.pi * G) / rho[0])
    say("  Mb=%.0e : r_f=%4.0f kpc, v_recul=%5.1f km/s (V_f=%5.1f), temps r_f/v = %.1f Gyr"
        % (Mb, rf, v, V, rf / v * 0.97779))
with open("v3_bord_B_out.txt", "w") as fh:
    fh.write("\n".join(out) + "\n")
