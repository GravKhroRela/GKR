#!/usr/bin/env python3
"""1119 V -- the 1115 V Eddington routine (lcdm_testparticle.py / sims_gen.py) applied to a Hernquist
sphere, whose ergodic DF is known in closed form (Hernquist 1990)."""
import numpy as np
G = 4.30091e-6; a = 10.0; Mh = 1e12
rg = np.unique(np.concatenate([np.geomspace(1e-3, 0.99, 200), np.linspace(1.0, 12.0, 45), np.geomspace(12.25, 600, 300)]))
rho = Mh * a / (2 * np.pi * rg * (rg + a) ** 3); Psi = G * Mh / (rg + a)
lp = Psi[::-1]; lr = rho[::-1]; drdp = np.gradient(lr, lp)
E_grid = np.linspace(lp[1], lp[-1], 1500)
def edd(E):                                  # verbatim logic of the 1115 routine
    m = lp < E
    x = lp[m]; y = drdp[m]
    s = np.sqrt(np.maximum(E - x, 0))
    return np.trapezoid(y[::-1], -2 * s[::-1]) if len(x) > 1 else 0.0
F = np.array([edd(E) for E in E_grid])
f1115 = np.gradient(F, E_grid) / (np.sqrt(8) * np.pi ** 2)
q = np.sqrt(E_grid * a / (G * Mh)); vg = np.sqrt(G * Mh / a)
fan = Mh / (8 * np.sqrt(2) * np.pi ** 3 * a ** 3 * vg ** 3) / (1 - q ** 2) ** 2.5 * (3 * np.arcsin(q) + q * np.sqrt(1 - q ** 2) * (1 - 2 * q ** 2) * (8 * q ** 4 - 8 * q ** 2 - 3))
out = [f"1115 routine on Hernquist: f<0 on {100*np.mean(f1115<0):.0f} % of grid; sign(F) of the integral: {np.sign(np.median(F)):+.0f} (should be +)"]
for qq in (0.2, 0.5, 0.8, 0.95):
    i = int(qq * len(E_grid)); out.append(f"  E/Emax={qq}: f1115 = {f1115[i]:+.3e}, exact = {fan[i]:.3e}")
print("\n".join(out)); open("out_check_1115_eddington_hernquist.txt", "w").write("\n".join(out) + "\n")
