"""Dossier 1143 (E): dwarf spheroidals as cold dust subhalos (inherited NFW, Read+19 pre-infall M200,
Dutton-Maccio c200 +-0.1 dex). Predict rho(150 pc), log-slope there, and Jeans sigma for Plummer stars."""
import numpy as np
from scipy.integrate import quad
G = 4.30091e-6; H = 0.7; RHOC = 277.5 * H**2
rows = [l.strip().split(",") for l in open("/home/claude/depot_gkr/data/astro/read2019_table1.csv") if l[0] not in "#n"]
lv = {l.split(",")[0]: l.strip().split(",") for l in open("/home/claude/depot_gkr/data/astro/dsph_847.csv") if l[0] not in "#n"}
out = []
def say(s): print(s); out.append(s)
mf = lambda x: np.log(1 + x) - x / (1 + x)
for r in rows:
    if r[1] != "dSph": continue
    name = r[0]; Mst = float(r[3]) * 1e6; R12 = float(r[5]); M200 = float(r[6]) * 1e9
    rho_obs, ep, em, gam_obs = float(r[9]) * 1e8, float(r[10]) * 1e8, float(r[11]) * 1e8, float(r[12])
    res = []
    for dc in (-0.1, 0.0, 0.1):
        c = 10**(0.905 - 0.101 * np.log10(M200 * H / 1e12) + dc)
        R200 = (3 * M200 / (4 * np.pi * 200 * RHOC))**(1 / 3); rs = R200 / c
        rho_s = M200 / (4 * np.pi * rs**3 * mf(c))
        x = 0.15 / rs; rho150 = rho_s / (x * (1 + x)**2); gam = -(1 + 3 * x) / (1 + x)
        Mdm = lambda rr: 4 * np.pi * rho_s * rs**3 * mf(rr / rs)
        a = R12 / 1.305   # Plummer scale from 3D half-light radius ~ 1.305 a; R12 given ~ projected; use a = R12
        a = R12
        nu = lambda rr: (1 + rr**2 / a**2)**-2.5
        Mt = lambda rr: Mdm(rr) + Mst * rr**3 / (rr**2 + a**2)**1.5
        s2r = lambda rr: quad(lambda t: nu(t) * G * Mt(t) / t**2, rr, 50 * a + 30 * rs, limit=200)[0] / nu(rr)
        # projected luminosity-weighted dispersion (isotropic)
        num = quad(lambda rr: 4 * np.pi * rr**2 * nu(rr) * s2r(rr), 1e-4, 20 * a, limit=200)[0]
        den = quad(lambda rr: 4 * np.pi * rr**2 * nu(rr), 1e-4, 20 * a, limit=200)[0]
        res.append((rho150, gam, np.sqrt(num / den)))
    key = "UrsaMinor" if name == "UMi" else name; sig_obs = lv[key][7] if key in lv else "?"
    say(f"{name:9s} M200={M200:.1e}: rho150 pred={res[1][0]:.2e} [{res[0][0]:.2e},{res[2][0]:.2e}] obs={rho_obs:.2e}(+{ep:.1e}/-{em:.1e}) "
        f"dlog={np.log10(res[1][0]/rho_obs):+.2f} | gamma pred={res[1][1]:.2f} obs={gam_obs:.2f} | sigma_iso pred={res[1][2]:.1f} [{res[0][2]:.1f},{res[2][2]:.1f}] obs={sig_obs}")
open("/home/claude/gkr/dossier_1143/E/out_e1143.txt", "w").write("\n".join(out) + "\n")
