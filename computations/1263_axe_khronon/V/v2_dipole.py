"""V1263 Q3: dipole on profile D with the transverse term read on a-hat.
(i) checks: k=0 -> 1255 values ; frozen axis (s=None) = q-hat form of 1255/1258.
(ii) frozen axis with F(|a|/a_s) vs F(|q|/q_s) (saturation thresholds).
(iii) lapse response (s = 1, Newtonian stiffness): the axis a-hat is a metric quantity, sourced by the term itself."""
import sys; sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings('ignore')
from lib1263 import *
from scipy.optimize import brentq
S0 = KU
print(f'checks: min H1(k=0) = {mineig(S0):+.5f} (1255: -0.21485) ; R(k=0) = {R_of(S0):+.5f} (note: -0.16955)')
print('\n(i) frozen axis (a-hat = q-hat = r-hat at frozen matter), F = 1:')
for kp in (0.23, 0.286, 0.29, 0.5, 1.0):
    S = block(kp, s=None)
    print(f'   k_perp={kp:5.3f}: min H1 = {mineig(S):+.5f}   R = {R_of(S):+.5f}')
print('\n(ii) frozen axis, saturating F: threshold a_s (min H1 = 0), on |a| (charge+baryons) and on |q| (charge only):')
for form in ('s2/(1+s2)', '1-exp(-s2)', 's/(1+s)'):
    for kp in (0.29, 0.5, 1.0):
        fa = lambda ws: mineig(block(kp, form, ws, s=None))
        fq = lambda ws: mineig(block(kp, form, ws, s=None, field=w))
        try: ta = brentq(fa, 1e-7, 1.0)
        except ValueError: ta = np.nan
        try: tq = brentq(fq, 1e-7, 1.0)
        except ValueError: tq = np.nan
        print(f'   F={form:10s} k={kp:4.2f}: stable for a_s < {ta:.3e} a0 (on |a|) ; q_s < {tq:.3e} a0 (on |q|)')
print('\n(iii) lapse response, Newtonian stiffness (s = 1), F = 1:')
for kp in (0.29, 0.5, 1.0, 2.0, 5.0, 20.0, 100.0):
    S = block(kp, s=1.0)
    print(f'   k_perp={kp:6.2f}: min H1 = {mineig(S):+.5f}   R = {R_of(S):+.5f}')
print('   stiffness multiplier s_c needed (min H1 = 0), F = 1:')
for kp in (0.29, 0.5, 1.0, 2.0):
    g = lambda ls: mineig(block(kp, s=10**ls))
    try:
        lsc = brentq(g, -3, 8)
        print(f'     k_perp={kp:4.2f}: s_c = {10**lsc:.3e}')
    except ValueError:
        print(f'     k_perp={kp:4.2f}: no root in [1e-3,1e8]: {g(-3):+.4f} {g(8):+.4f}')
print('   with saturating F (s=1), k=1:')
for form in ('s2/(1+s2)', 's/(1+s)'):
    for ws in (1e-3, 1.732e-3, 1e-2, 1.5e-2, 2.1e-2, 5e-2, 1.0):
        print(f'     F={form:10s} a_s={ws:.3e} a0: min H1 = {mineig(block(1.0, form, ws, s=1.0)):+.5f}')
