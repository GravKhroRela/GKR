"""Q2 (3D, isolated space): two offset Plummer spheres, accurate axisymmetric quadrature.
Energy E = (1/4pi) int eps(b_vec, h_vec) d^3x (G = a0 = 1).
Force on species i (rigid translation): F_i,z = (1/4pi) int w_i . d_z f_i d^3x,  w_i = d eps/d f_i.
Momentum: F_b + F_c = (1/4pi) int d_z eps = 0 if E translation invariant.
Cross-check: F_c,z = dE/dd (charge at z = -d) by central finite difference.
Models N, M1, M2 as in q2_momentum3d.py (model_w)."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from q2_momentum3d import model_w

def plum_field(x, z, M, s, zc):
    r2 = x**2 + (z - zc)**2
    q = (r2 + s**2) ** -1.5
    f = np.array([-M * x * q, -M * (z - zc) * q])          # (x, z) components
    q5 = (r2 + s**2) ** -2.5
    dzf = np.array([3 * M * x * (z - zc) * q5, -M * q + 3 * M * (z - zc)**2 * q5])
    return f, dzf

def grid(nr, nt, R0=2.0, rmax=1e4):
    t, wt = leggauss(nr)
    # r = R0 * u/(1-u) mapped on [0, rmax]
    umax = rmax / (R0 + rmax)
    u = 0.5 * umax * (t + 1); wu = 0.5 * umax * wt
    r = R0 * u / (1 - u); wr = wu * R0 / (1 - u)**2
    c, wc = leggauss(nt)          # cos(theta)
    Rr, Cc = np.meshgrid(r, c, indexing='ij')
    W = np.outer(wr * r**2, wc) * 2 * np.pi
    x = Rr * np.sqrt(1 - Cc**2); z = Rr * Cc
    return x.ravel(), z.ravel(), W.ravel()

def to3(a):  # (2, n) -> (3, n) with zero y component
    return np.array([a[0], np.zeros_like(a[0]), a[1]])

def forces(model, d, nr, nt, Mb=1.0, sb=0.7, Mc=2.0, sc=2.5, R0=2.0):
    x, z, W = grid(nr, nt, R0)
    b, dzb = plum_field(x, z, Mb, sb, 0.0)
    h, dzh = plum_field(x, z, Mc, sc, -d)
    wb, wh, e = model_w(model, to3(b), to3(h))
    Fb = (W * (wb[0] * dzb[0] + wb[2] * dzb[1])).sum() / (4 * np.pi)
    Fc = (W * (wh[0] * dzh[0] + wh[2] * dzh[1])).sum() / (4 * np.pi)
    E = (W * e).sum() / (4 * np.pi)
    # fraction of mass of each species in polarized region (M2 / M1 meaningful)
    return Fb, Fc, E

if __name__ == '__main__':
    L = []
    def P(s): print(s); L.append(s)
    P('Isolated two-Plummer test. Mb=1 s=0.7 at origin; Mc=2 s=2.5 at z=-d. Newton mutual force for points: Mb*Mc/d^2.')
    for d in [0.0, 0.5, 1.0, 3.0, 6.0, 20.0]:
        for m in ['N', 'M1', 'M2']:
            for nr, nt in [(400, 200), (800, 400), (1600, 600)]:
                Fb, Fc, E = forces(m, d, nr, nt)
                P('d=%5.1f %-2s nr=%4d nt=%3d  F_b,z=% .7e  F_c,z=% .7e  (F_b+F_c)/max|F|=% .2e' % (
                    d, m, nr, nt, Fb, Fc, (Fb + Fc) / max(abs(Fb), abs(Fc), 1e-300)))
            # finite-difference cross-check of F_c
            dd = 1e-3
            if d > 0:
                Ep = forces(m, d + dd, 1600, 600)[2]; Em = forces(m, d - dd, 1600, 600)[2]
                P('            dE/dd (= F_c,z expected) = % .7e' % ((Ep - Em) / (2 * dd)))
    open('q2_quad_out.txt', 'w').write('\n'.join(L) + '\n')
