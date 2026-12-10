"""
1117 / V -- mass thresholds: m at which the heat-flux force a_P/g reaches 0.03 (tau bound of v26)
and 1 (blow-out), for the heating sources of v1117.py. Also the instantaneous Chandrasekhar power
of an LMC-class satellite at 50 kpc (cold medium, factor 2).
"""
import numpy as np
from scipy.optimize import brentq
import v1117 as M

UL = M.UNIT_L
Mbar, a_b, b_b = 1.5e10, 5.0, 1.5
I_bar = Mbar * (a_b**2 + b_b**2) / 5
SRC = {
    "bar MW GKR (r=5 kpc)": (175e3, 40.0 * I_bar * 18.0, 5),
    "bar MW GKR (r=10 kpc)": (175e3, 40.0 * I_bar * 18.0, 10),
    "bar MW obs (r=5 kpc)": (175e3, 40.0 * I_bar * 4.5, 5),
    "LMC-like 2 Gyr (r=20 kpc)": (175e3, 1.5e11 * 175**2 * np.log(5) / 2, 20),
    "LMC-like 2 Gyr (r=50 kpc)": (175e3, 1.5e11 * 175**2 * np.log(5) / 2, 50),
    "feedback dwarf 0.1 Gyr (r=1 kpc)": (50e3, (0.3**2 * 0.3 * 50**2 / 4 / 0.1) * 50**2 * 2 / M.GKPC, 1),
}


def ratio(m_eV, V, L, r):
    return M.eddington_profile(m_eV, V, L * UL, [r * M.kpc], "")[0][6]


print("m (eV) at which a_P/g = 0.03 and = 1")
for k, (V, L, r) in SRC.items():
    out = []
    for target in (0.03, 1.0):
        f = lambda lm: np.log(ratio(10**lm, V, L, r) / target)
        try:
            out.append(f"{10**brentq(f, -3.5, -0.5):.2e}")
        except ValueError:
            out.append("n/a")
    print(f"  {k:36s} L={L:9.2e}:  a_P/g=0.03 at m={out[0]}   a_P/g=1 at m={out[1]}")

# instantaneous Chandrasekhar power, LMC-class at 50 kpc in SIS, cold medium x2, lnL = 3
G = M.GKPC
for r in (50, 30):
    P = 2 * G * (1.5e11) ** 2 * 3 * 175 / r**2 * 1.023  # Msun (km/s)^2 / Gyr
    print(f"  instantaneous LMC-class dynamical-friction power at r={r} kpc: {P:.2e} Msun (km/s)^2/Gyr")
    for m_eV in (6e-3, 8e-3, 1e-2):
        print(f"     m={m_eV:g}: a_P/g at r={r}: {ratio(m_eV, 175e3, P, r):.3f}")
