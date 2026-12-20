"""V1255 - basic constants of the note (section 8) and the initial cloud energy (section 21)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
U = Units(1.0)
print('L kpc', U.Lkpc, ' ell kpc', U.ell / KPC, ' t_c Myr', U.tc / MYR, ' E_u J', U.Eu)
print('A', U.A, ' B', U.B, ' kappa_bar', U.kb)
# stock: v'(q*)=g_b at 180 kpc
xs = 180 / U.Lkpc
ws = w_law(U.yb(xs))[0]
Mc = U.msun(xs**2 * ws)
print('q*/a0 at 180 kpc', ws, ' M_c Msun', Mc, ' yb(180)', U.yb(xs))
# cloud: uniform b to R_i=500 kpc, inactive, box 4 Mpc
xi = 500 / U.Lkpc; X = 4000 / U.Lkpc
mt = U.mred(Mc)
b = 3 * mt * U.A / xi**3
print('cloud b', b, '  w(R_i)', mt / xi**2)
from scipy.integrate import quad
w = lambda x: mt * min(x / xi, 1)**3 / x**2
e_b = quad(lambda x: x**2 * b * U.phi(x), 0, xi, limit=200)[0]
e_F = quad(lambda x: x**2 * U.B * (-w(x)**2 / 2), 0, xi, limit=200)[0] + quad(lambda x: x**2 * U.B * (-w(x)**2 / 2), xi, X, limit=200)[0]
print('cloud energy e = ', e_b + e_F, ' (note -0.29055928)', ' parts', e_b, e_F)
# period, omega
p = 1.214966; a = 1 / 16
print('internal period Myr', 2 * np.pi * U.tc / np.sqrt(a * p) / MYR)
# cases table consistency p = d^2/(4 zeta)
for c, (z, pp, d) in dict(A=(0.10, 1.1753, 0.6856), B=(0.03, 1.6686, 0.4475), C=(0.10, 1.2879, 0.7177), D=(0.16, 1.2150, 0.8818)).items():
    print(c, 'b_f=d/2zeta', d / (2 * z), ' d^2/4zeta', d**2 / (4 * z), ' vs p', pp)
