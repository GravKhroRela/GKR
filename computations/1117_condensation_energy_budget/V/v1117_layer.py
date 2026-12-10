"""
1117 / V -- heat flux through the disc-plane charge layer (1113: Sigma_c up to a0/2piG ~ 129 Msun/pc^2).
Bar heat produced in-plane (R < 5 kpc) must leave the layer vertically: force per unit layer mass
a_z = 2 kappa F / vbar, F = L/(2 pi R^2) per face; compare with the layer's vertical restoring
field ~ 2 pi G (Sigma_c + Sigma_b). vbar taken from the spherical steady solution at r = 5 kpc (v1117.py).
Order of magnitude only (I).
"""
import numpy as np
import v1117 as M
Mbar, a_b, b_b = 1.5e10, 5.0, 1.5
I_bar = Mbar * (a_b**2 + b_b**2) / 5
pc2 = M.Msun / M.pc**2
for lab, L in (("bar GKR", 40 * I_bar * 18), ("bar obs", 40 * I_bar * 4.5)):
    for m_eV in (6e-3, 8e-3, 1e-2, 1.2e-2):
        row = M.eddington_profile(m_eV, 175e3, L * M.UNIT_L, [5 * M.kpc], "")[0]
        vb = row[2] * M.c
        R = 5 * M.kpc
        F = L * M.UNIT_L / (2 * np.pi * R**2)
        az = 2 * M.kop(m_eV) * F / vb
        for Sc in (30, 100):
            gz = 2 * np.pi * M.G * (Sc + 50) * pc2
            tau_l = M.kop(m_eV) * Sc * pc2
            print(f"{lab:8s} m={m_eV:6.3g}  Sigma_c={Sc:3d} Msun/pc2: tau_layer={tau_l:8.1e}  "
                  f"a_z/g_z={az/gz:6.3f}")
