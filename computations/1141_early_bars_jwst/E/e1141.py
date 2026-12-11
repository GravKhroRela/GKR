"""Dossier 1141 (E): bar instability of M1149-BSG-z5 (z = 5.1) under the GKR law. Exponential disc (+ optional bulge),
thin-disc baryonic field in the plane, the algebraic law for the total field, ELN parameter, disc fraction, rotation
period, and the charge oscillator frequency (1108) vs the rotation frequency. Units kpc, km/s, Msun."""
import numpy as np
from scipy.special import i0, i1, k0, k1

G = 4.30091e-6; A0 = 3493.0
def law_g(gb):
    lo = np.zeros_like(gb); hi = np.full_like(gb, A0 * (1 - 1e-13))
    for _ in range(80):
        mid = 0.5 * (lo + hi); f = 2 * mid * ((1 - mid / A0)**-0.5 - 1) - gb
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    q = 0.5 * (lo + hi); return gb + q, q
out = []
def say(s): print(s); out.append(s)
Mstar = 10**10.45; Re = 2.61
R = np.linspace(0.05, 20, 4000)
for fgas in (0.0, 0.3, 0.6):
    for fbul in (0.0, 0.3):
        Mb = Mstar / (1 - fgas)
        Md = Mb * (1 - fbul * (1 - fgas)); Mbul = Mb - Md
        Rd = Re / 1.678
        y = R / (2 * Rd)
        Vd2 = 4 * np.pi * G * (Md / (2 * np.pi * Rd**2)) * Rd * y**2 * (i0(y) * k0(y) - i1(y) * k1(y))
        abul = 0.5 / 1.815 * 1.0 if fbul > 0 else 1.0   # compact bulge, Re_bul = 0.5 kpc
        Vb2 = G * Mbul * R / (R + abul)**2
        gb = (Vd2 + Vb2) / R
        g, q = law_g(gb)
        V = np.sqrt(g * R); Vmax = V.max()
        eps = Vmax / np.sqrt(G * Md / Rd)
        i22 = np.argmin(abs(R - 2.2 * Rd))
        fdisc = Vd2[i22] / (g[i22] * R[i22])
        Om = V[i22] / R[i22]; Trot = 2 * np.pi / Om * 0.9778     # Gyr
        # charge density near 2.2 Rd (spherical estimate of the law's phantom) and oscillator frequency
        Mq = q * R**2 / G; rho_c = np.gradient(Mq, R) / (4 * np.pi * R**2)
        nu = g[i22] / gb[i22]
        w0 = np.sqrt(4 * np.pi * G * max(rho_c[i22], 0) * nu)
        say(f"fgas={fgas} fbul={fbul}: Mb={Mb:.2e} Md={Md:.2e} Rd={Rd:.2f} gb(2.2Rd)/a0={gb[i22]/A0:.2f} "
            f"Vmax={Vmax:.0f} eps_ELN={eps:.2f} disc fraction(2.2Rd)={fdisc:.2f} T_rot={Trot*1e3:.0f} Myr "
            f"omega0/Omega={w0/Om:.2f} charge share q/g={q[i22]/g[i22]:.2f}")
say("Age of Universe at z=5.1 ~ 1.1-1.2 Gyr; bar growth in a cold self-gravitating disc ~ a few T_rot.")
open("/home/claude/gkr/dossier_1141/E/out_e1141.txt", "w").write("\n".join(out) + "\n")
