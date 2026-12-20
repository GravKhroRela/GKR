"""1251 / V - Laplace (tension) term B = 2K int u'^2/r dr of the trial walls used in v5/v3, k = 0.3 (PI0 units).
Run: python3 -I -B v6_laplace.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1251/V')
from lib1251 import *
K = 0.3 * KU
out = ['# B = 2K int u\'^2/r dr, k = 0.3, PI0 units ; planar-wall requirement sigma*^2 rho_coex(q_b) + B with q_b = G N_MW/R_h^2']
for r0, w in ((200., 200.), (300., 200.), (350., 200.), (200., 400.), (250., 400.), (300., 400.), (300., 300.), (250., 600.)):
    r = np.linspace(r0, r0 + w, 20001)
    lam, u, up, upp, lamu, lamp = lam_profile(r, r0, w)
    B = np.trapezoid(2 * K * up**2 / r, r) / PI0
    Rh = r0 + w / 2; qb = G * N_MW / Rh**2
    req = (PI0 / 2 + U1(qb) / FOURPIG) / PI0 + B
    out.append('r0 = %4.0f w = %4.0f R_h = %4.0f : B = %.3f ; sigma*^2 rho_coex(q_b) = %.3f ; total requirement %.3f PI0 = %.2f rho0 sigma*^2'
               % (r0, w, Rh, B, req - B, req, req))
print('\n'.join(out)); open('/home/claude/gkr/dossier_1251/V/v6_laplace_out.txt', 'w').write('\n'.join(out) + '\n')
