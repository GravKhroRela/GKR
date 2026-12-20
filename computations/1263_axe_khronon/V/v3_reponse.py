"""V1263 Q2/Q3 checks of the lapse response: limits, box tail, critical k, saturation thresholds with response,
tilt of a-hat relative to grad u in the unstable/critical eigenvector, size of the coupling in the law region."""
import sys; sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings('ignore')
import lib1263 as L6
from lib1263 import *
from scipy.optimize import brentq
print(f'limit s=1e8, k=1: {mineig(block(1.0, s=1e8)):+.5f} (frozen: +0.52783) ; s=1e-6, k=1: {mineig(block(1.0, s=1e-6)):+.5f} (free: -0.21485)')
# tail sensitivity: Dirichlet psi_N = 0 instead of exterior harmonic tail
K0 = L6.KPSI.copy(); KD = K0.copy(); KD[-1, -1] += 1e12
L6.KPSI = KD; vD = mineig(L6.block(1.0, s=1.0)); L6.KPSI = K0
print(f'k=1, s=1: exterior tail {mineig(block(1.0, s=1.0)):+.5f} ; Dirichlet at box {vD:+.5f}')
kc = brentq(lambda k: mineig(block(k, s=1.0)), 0.29, 1.0)
print(f'critical k_perp with Newtonian lapse response (F=1): k_c = {kc:.4f}  (frozen axis: 0.286)')
for form in ('s2/(1+s2)', '1-exp(-s2)', 's/(1+s)'):
    for kp in (0.5, 1.0, 2.0):
        try:
            t = brentq(lambda ws: mineig(block(kp, form, ws, s=1.0)), 1e-8, 1.0)
        except ValueError:
            t = np.nan
        print(f'   s=1, F={form:10s} k={kp:3.1f}: stable for a_s < {t:.3e} a0')
# eigenvector at k=1, s=1: reconstruct psi and the tilt ratio beta/(U/(x u'))
from scipy.linalg import eigh, solve
kp = 1.0
S = block(kp, s=1.0)
ev, V = eigh(S, Mm, subset_by_index=[0, 0]); Uv = V[:, 0]
F = np.ones_like(x)
c = -Vn * 2 * kp * F * up[idx] / (x**2 * wt[idx])
Bm = np.zeros((N - 1, N)); Bm[np.arange(N - 1), np.arange(N - 1)] = c
Cm = Bc * L6.KPSI.copy(); Cm[np.arange(N - 1), np.arange(N - 1)] += Vn * 2 * kp * up[idx]**2 / (x**2 * wt[idx]**2)
psi = -solve(Cm, Bm.T @ Uv)
beta = psi[:N - 1] / (x * wt[idx]); tu = Uv / (x * up[idx])
r = x * U.Lkpc
print('\nk=1, s=1, lowest mode: tilt of a-hat (beta) vs tilt of grad u (U/(x u\')) :')
for rk in (300, 391, 450, 550, 700):
    i = np.argmin(abs(r - rk)); print(f'   r={rk} kpc: beta/tilt_u = {beta[i]/tu[i]:+.3f}')
print('\nsize of the coupling 2k u\'^2/(x^2 w_t^2) vs field stiffness 2B/x^2  -> ratio k u\'^2/(B w_t^2) :')
for rk in (10, 50, 100, 150, 180, 300, 391, 550, 700):
    i = np.argmin(abs(r - rk)); print(f'   r={rk:4d} kpc: u\'={up[idx][i]:+.3e}  w_t={wt[idx][i]:.3e}  u\'^2/(B w_t^2) = {up[idx][i]**2/(Bc*wt[idx][i]**2):.3e}')
