"""Q2 (3D): total force on each component for two offset Plummer spheres (baryons, charge),
from an explicitly written energy E = (a0^2/4piG) int eps(b_vec, h_vec) d^3x on a periodic FFT grid.
Units G = a0 = 1. Three local energies:
  N  : Newton, eps = -1/2 |b+h|^2
  M1 : eps = eps_rad(|b|, |h|)               (constraint |X| >= |h|, X free)
  M2 : X = h + y bhat, y >= 0 (QUMOND-type)  eps = -1/2|b+h|^2 + min_y[-|b|y + v(|X|)] - v(|h|)
Force on species i: F_i = int rho_i (-grad Psi_i),  lap Psi_i = div w_i, w_i = d eps / d f_i   (A)
cross-check:        F_i,k = (1/4pi) int w_i . d_k f_i                                       (B)
"""
import numpy as np, sys
from common import pstar, vp, v, g_bar, g_mob

def plummer_rho(X, Y, Z, M, s, zc):
    r2 = X**2 + Y**2 + (Z - zc)**2
    return 3 * M / (4 * np.pi * s**3) * (1 + r2 / s**2) ** -2.5

def fields(rho, K):
    kx, ky, kz, k2 = K
    rk = np.fft.fftn(rho)
    phik = np.where(k2 > 0, -4 * np.pi * rk / np.where(k2 > 0, k2, 1), 0)
    f = [np.real(np.fft.ifftn(-1j * kk * phik)) for kk in (kx, ky, kz)]  # f = -grad phi
    return np.array(f)

def grad(a, K):
    ak = np.fft.fftn(a)
    return np.array([np.real(np.fft.ifftn(1j * kk * ak)) for kk in K[:3]])

def proj_L(w, K):
    kx, ky, kz, k2 = K
    wk = [np.fft.fftn(c) for c in w]
    div = (kx * wk[0] + ky * wk[1] + kz * wk[2])
    s = np.where(k2 > 0, div / np.where(k2 > 0, k2, 1), 0)
    return np.array([np.real(np.fft.ifftn(kk * s)) for kk in (kx, ky, kz)])

def norm(a):
    return np.sqrt((a**2).sum(0))

def model_w(model, b, h):
    B = norm(b); H = norm(h)
    if model == 'N':
        w = -(b + h); return w, w.copy(), -0.5 * norm(b + h)**2
    if model == 'M1':
        bh = b / np.maximum(B, 1e-300); hh = h / np.maximum(H, 1e-300)
        gb = g_bar(B.ravel(), H.ravel()).reshape(B.shape)
        gm = g_mob(B.ravel(), H.ravel()).reshape(B.shape)
        from common import eps
        e = eps(B.ravel(), H.ravel()).reshape(B.shape)
        return -gb * bh, -gm * hh, e
    if model == 'M2':
        bh = b / np.maximum(B, 1e-300)
        hpar = (h * bh).sum(0)
        def fprime(y):
            X = h + y * bh; Xn = norm(X)
            return -B + vp(Xn.ravel()).reshape(B.shape) * (hpar + y) / np.maximum(Xn, 1e-300)
        f0 = fprime(np.zeros_like(B))
        lo = np.zeros_like(B); hi = np.full_like(B, 2.0)
        act = f0 < 0
        for _ in range(70):
            mid = 0.5 * (lo + hi)
            fm = fprime(mid)
            pos = (fm > 0) | ~np.isfinite(fm)
            hi = np.where(pos, mid, hi); lo = np.where(pos, lo, mid)
        y = np.where(act, 0.5 * (lo + hi), 0.0)
        X = h + y * bh; Xn = norm(X); Xh = X / np.maximum(Xn, 1e-300)
        vX = vp(Xn.ravel()).reshape(B.shape)
        vH = vp(H.ravel()).reshape(B.shape)
        hh = h / np.maximum(H, 1e-300)
        wh = -(b + h) + vX * Xh - vH * hh
        t = vX * Xh
        t_perp = t - (t * bh).sum(0) * bh
        wb = -(b + h) - y * bh + (y / np.maximum(B, 1e-300)) * t_perp
        e = -0.5 * norm(b + h)**2 - B * y + v(Xn.ravel()).reshape(B.shape) - v(H.ravel()).reshape(B.shape)
        return wb, wh, e

def run(N, L, d, Mb=1.0, sb=0.7, Mc=2.0, sc=2.5, models=('N', 'M1', 'M2')):
    x = (np.arange(N) - N // 2) * (L / N)
    X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
    k = 2 * np.pi * np.fft.fftfreq(N, d=L / N)
    kx, ky, kz = np.meshgrid(k, k, k, indexing='ij')
    K = (kx, ky, kz, kx**2 + ky**2 + kz**2)
    dV = (L / N)**3
    rb = plummer_rho(X, Y, Z, Mb, sb, +d / 2); rc = plummer_rho(X, Y, Z, Mc, sc, -d / 2)
    b = fields(rb, K); h = fields(rc, K)
    res = {}
    for m in models:
        wb, wh, e = model_w(m, b, h)
        gB = -proj_L(wb, K); gC = -proj_L(wh, K)        # accelerations (a0 units)
        FA_b = (rb * gB).sum(axis=(1, 2, 3)) * dV
        FA_c = (rc * gC).sum(axis=(1, 2, 3)) * dV
        FB_b = np.array([(wb * gf).sum() for gf in [None]] if False else
                        [((wb * grad(b[j], K)[kk]).sum(0) if False else 0) for j, kk in []]) if False else None
        # formula (B): F_k = (1/4pi) sum_j int w_j d_k f_j
        Gb = [grad(b[j], K) for j in range(3)]; Gh = [grad(h[j], K) for j in range(3)]
        FB_b = np.array([sum((wb[j] * Gb[j][kk]).sum() for j in range(3)) for kk in range(3)]) * dV / (4 * np.pi)
        FB_c = np.array([sum((wh[j] * Gh[j][kk]).sum() for j in range(3)) for kk in range(3)]) * dV / (4 * np.pi)
        E = e.sum() * dV / (4 * np.pi)
        res[m] = dict(FA_b=FA_b, FA_c=FA_c, FB_b=FB_b, FB_c=FB_c, E=E,
                      frac_pol=None)
        if m == 'M2':
            res[m]['frac_branch'] = None
    return res

if __name__ == '__main__':
    lines = []
    def P(s):
        print(s); lines.append(s)
    P('Two Plummer spheres, G=a0=1 (length unit sqrt(G Mb/a0)). Baryons Mb=1, s=0.7 at z=+d/2; charge Mc=2, s=2.5 at z=-d/2.')
    P('F = total force on component (z-component; x,y ~ 0). (A) Poisson/curl-free projection ; (B) field-gradient formula.')
    for N, L in [(64, 40.0), (96, 40.0), (128, 40.0)]:
        for d in [1.0, 3.0, 6.0]:
            res = run(N, L, d)
            for m in ('N', 'M1', 'M2'):
                r = res[m]
                fb, fc = r['FA_b'][2], r['FA_c'][2]
                tot = r['FA_b'] + r['FA_c']
                P('N=%3d d=%.1f %-2s  F_b,z(A)=% .6e  F_c,z(A)=% .6e  |sum|/|F_b|=%.2e  |sum_xyz|=%.1e  (B): F_b=% .6e F_c=% .6e  E=% .6f' % (
                    N, d, m, fb, fc, abs(fb + fc) / max(abs(fb), 1e-300), np.abs(tot).max(), r['FB_b'][2], r['FB_c'][2], r['E']))
    open('q2_fft_periodic_out.txt', 'w').write('\n'.join(lines) + '\n')
