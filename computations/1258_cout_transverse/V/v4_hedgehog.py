"""V1258 - Q2/Q4: GL texture (axis) stiffness that comes WITH k_perp=1, for the planar structure
A_ai = u (delta_ai - n_a n_i)/sqrt2, n = q^ (radial).  K1=K2=K3=K.  Energy density (K_u/2)|grad u|^2 <-> M_par |grad u|^2
=> K_u = 2 M_par K = 2K.  Hedgehog n = e_r at u=1: f_tex = c_tex K / r^2 -> in GKR units (k_n K_u/2) |grad e_r|^2 = k_n K_u / r^2,
so k_n(equiv) = c_tex/2.  Energy of the hedgehog: E/E_u = k_n int u^2 dx (E_u = 4 pi K_u L).  Pressure equivalent k_n Pi0 (L/R)^2."""
import numpy as np
def A_of(X, kind):
    r = np.linalg.norm(X); n = X / r
    if kind == 'planaire':
        return (np.eye(3) - np.outer(n, n)) / np.sqrt(2)
    if kind == 'polaire (z fixe, n orbital)':
        return np.outer([0, 0, 1.], n)
def ftex(X, kind, h=1e-6, K=(1., 1., 1.)):
    dA = np.zeros((3, 3, 3))
    for k in range(3):
        e = np.zeros(3); e[k] = h
        dA[k] = (A_of(X + e, kind) - A_of(X - e, kind)) / (2 * h)
    K1, K2, K3 = K
    t1 = np.sum(dA**2); t2 = np.sum(np.einsum('iai->a', dA)**2); t3 = np.einsum('iaj,jai->', dA, dA)
    return K1 * t1 + K2 * t2 + K3 * t3
rng = np.random.default_rng(0)
for kind in ('planaire', 'polaire (z fixe, n orbital)'):
    vals = []
    for _ in range(200):
        v = rng.normal(size=3); v /= np.linalg.norm(v); r = 0.37
        vals.append(ftex(r * v, kind) * r**2)
    print(f'{kind:30s}: c_tex = r^2 f_tex / K: mean {np.mean(vals):.4f} (min {np.min(vals):.4f}, max {np.max(vals):.4f})')
c = np.mean([ftex(0.37 * v / np.linalg.norm(v), 'planaire') * 0.37**2 for v in rng.normal(size=(50, 3))])
kn = c / 2
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1255/V')
from lib1255 import Units
d = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz'); x, u = d['x'], d['u']; U = Units(1.0)
Iu2 = np.trapezoid(u**2, x)
print(f'planar, weak coupling: k_n(equiv) = {kn:.3f} (K_n/K_u, weight u^2)')
print(f'int u^2 dx (profile D) = {Iu2:.4f}  -> hedgehog energy = {kn*Iu2:.3f} E_u  vs formation margin 0.011405 E_u (ratio {kn*Iu2/0.011405:.0f})')
print(f'k_n allowed by the margin: {0.011405/Iu2:.4f}')
for Rk in (391., 549.9, 700.):
    print(f'  equivalent inward pressure k_n Pi0 (L/R)^2 at R={Rk:.0f} kpc: {kn*(U.Lkpc/Rk)**2:.3f} Pi0')
# law region: hedgehog density k_n u^2/x^2 (Pi0) vs carriers' gain b = rho/rho0 (isothermal estimate, V=200 km/s)
G = 6.6743e-11; KPC = 3.0857e19
rho0 = 3.45e-15 / 248e3**2
for rk in (2., 8., 50., 180.):
    rho = (200e3)**2 / (4 * np.pi * G * (rk * KPC)**2); b = rho / rho0; xx = rk / U.Lkpc
    du = 4 * kn / (np.pi**2 * b * xx**2)
    print(f'  r={rk:5.0f} kpc: b~{b:.3e}, k_n/x^2={kn/xx**2:.3e} ; b x^2/k_n={b*xx**2/kn:.2f} ; delta u~{du:.3f}, delta lam~{np.pi**2/4*du**2:.4f}')
