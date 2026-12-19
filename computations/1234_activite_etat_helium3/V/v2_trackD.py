"""1234 / V - Q2 (track D: degenerate states) and Q4 (two-length structure).

Wall units: K_u = 1, PI0 = 1, lengths in ell = sqrt(K_u/PI0) = 349 kpc, time in ell/c.
 (a) planar wall of a symmetric anisotropy f = (K_a/2) sin^2(pi u) = 2 K_a lam(1-lam): tension, width.
 (b) planar coexistence wall of the v27 relaxed penalty W = Pi(lam) - lam/2 (mu = PI0/2): tension sigma_c.
 (c) relativistic kink under a bias h (empty fond: W = Pi(lam), h = PI0/2): dP/dt = -h, speed, time to 0.9c.
 (d) track D by a uniform proper gain c: degeneracy at the wall needs c = PI0/2 + U1(q)/4piG; fond bound 0.46 PI0.
 (e) Laplace pressure 2 sigma/R ; snowplow speed sqrt(F/rho(r_ex)) ; Peierls pinning.
 (f) Q4: K_a for a 300-600 kpc wall ; triplet shift ; Hardy threshold of a truncated isothermal halo with K_a.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1234/V")
import numpy as np
from scipy.integrate import simpson, cumulative_trapezoid
from scipy.linalg import eigh_tridiagonal
from lib1234 import (PI0, KU, ELL, SIGS, G, FOURPIG, U1, N_MW, REX, RHOBAR, C_KMS, A0, planar_tension,
                     mw_law_profile, V_inf, KPC_M)

out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))
MYR_PER_ELLC = ELL * KPC_M / (C_KMS * 1e3) / 3.156e13   # ell/c in Myr


def wall_profile_planar(W, n=200001):
    """x(u) for a planar wall between degenerate minima: x = int du / sqrt(2W)"""
    u = np.linspace(1e-6, 1 - 1e-6, n)
    lam = np.sin(np.pi * u / 2)**2
    x = cumulative_trapezoid(1 / np.sqrt(np.clip(2 * W(lam), 1e-300, None)), u, initial=0)
    return u, lam, x


# (a) symmetric anisotropy
P('(a) symmetric anisotropy f = 2 K_a lam(1-lam)  [wall units]')
for Ka in (0.25, 1.0, 4.0):
    W = lambda l, Ka=Ka: 2 * Ka * l * (1 - l)
    s = planar_tension(W)
    u, lam, x = wall_profile_planar(W)
    w1090 = np.interp(0.1, lam, x) - np.interp(0.9, lam, x)
    P('   K_a=%.2f  sigma = %.5f  (2/pi) sqrt(K_a) = %.5f ;  10-90%% width = %.4f ; 0.699/sqrt(K_a) = %.4f'
      % (Ka, s, 2 / np.pi * np.sqrt(Ka), abs(w1090), 2 * np.arctanh(0.8) / np.pi / np.sqrt(Ka)))

# (b) coexistence wall of the relaxed penalty
P('(b) relaxed penalty at coexistence: W = lam/(1+lam) - lam/2 = lam(1-lam)/(2(1+lam))')
Wc = lambda l: l / (1 + l) - l / 2
sig_c = planar_tension(Wc)
u, lam, x = wall_profile_planar(Wc)
wc = abs(np.interp(0.1, lam, x) - np.interp(0.9, lam, x))
P('   sigma_c = %.4f PI0 ell = %.1f PI0 kpc ; 10-90%% width = %.3f ell = %.0f kpc' % (sig_c, sig_c * ELL, wc, wc * ELL))
P('   Laplace pressure 2 sigma_c / R : R=250: %.2f ; 300: %.2f ; 400: %.2f ; 500: %.2f ; 700: %.2f PI0'
  % tuple(2 * sig_c * ELL / R for R in (250, 300, 400, 500, 700)))

# (c) relativistic kink in a bias
P('(c) relativistic kink, empty fond (W = Pi(lam), bias h = W(1)-W(0) = 1/2), c = 1, K = 1')
L, dx = 40.0, 0.01
xg = np.arange(-L, L + dx, dx)
uc, lamc, xc = wall_profile_planar(Wc)
xc = xc - np.interp(0.5, lamc[::-1], xc[::-1])
u = np.interp(xg, -xc[::-1] * -1 if False else xc[::-1], uc[::-1])   # coexistence profile, active (u=1) on the left
u = np.interp(xg, xc[::-1], uc[::-1], left=1.0, right=0.0)
up_ = np.zeros_like(u)
dt = 0.5 * dx
Wp = lambda l: 1 / (1 + l)**2           # dW/dlam
def acc(u):
    lap = np.zeros_like(u); lap[1:-1] = (u[2:] - 2 * u[1:-1] + u[:-2]) / dx**2
    lam = np.sin(np.pi * u / 2)**2
    return lap - 0.5 * np.pi * np.sin(np.pi * u) * Wp(lam)
v = up_ + 0.5 * dt * acc(u)
ts, Ps, Xs = [], [], []
t = 0.0
for k in range(int(16.0 / dt)):
    u = u + dt * v
    u[0], u[-1] = 1.0, 0.0
    a = acc(u)
    v = v + dt * a
    t += dt
    if k % 100 == 0:
        ut = v - 0.5 * dt * a
        ux = np.gradient(u, dx)
        Ps.append(-simpson(ut * ux, x=xg)); ts.append(t)
        wgt = ux**2
        Xs.append(simpson(xg * wgt, x=xg) / simpson(wgt, x=xg))   # centroid of the gradient energy
ts, Ps, Xs = map(np.array, (ts, Ps, Xs))
dPdt = np.polyfit(ts[ts > 1], Ps[ts > 1], 1)[0]
vel = np.gradient(Xs, ts)
P('   dP/dt = %.4f (expected -h = -0.5 ; momentum along +x)' % dPdt)
M = sig_c
vrig = lambda t: (0.5 * t / M) / np.sqrt(1 + (0.5 * t / M)**2)
P('   wall centroid moves toward the active side (x<0): X(0)=%.2f, X(4)=%.2f, X(8)=%.2f, X(16)=%.2f ell'
  % (Xs[0], np.interp(4, ts, Xs), np.interp(8, ts, Xs), Xs[-1]))
P('   centroid |v|/c at t = 1, 2, 4, 8 ell/c : %.3f %.3f %.3f %.3f ; rigid kink (M = sigma_c): %.3f %.3f %.3f %.3f'
  % tuple([abs(np.interp(t, ts, vel)) for t in (1, 2, 4, 8)] + [vrig(t) for t in (1, 2, 4, 8)]))
t9 = 0.9 / np.sqrt(1 - 0.81) * M / 0.5
P('   rigid kink reaches 0.9 c at t = %.2f ell/c = %.2f Myr (no charge in the wall)' % (t9, t9 * MYR_PER_ELLC))
P('   ell/c = %.3f Myr' % MYR_PER_ELLC)

# (c') clean track-D test: symmetric anisotropy K_a = 1 plus a small bias h = 0.5 (both poles locally stable)
P("(c') symmetric anisotropy K_a = 1 + bias h lam, h = 0.5 (both poles stable): rigid kink expected, M = 2/pi")
Ka, hb = 1.0, 0.5
Wp2 = lambda l: 2 * Ka * (1 - 2 * l) + hb
u = 1 / (1 + np.exp(xg / (1 / (np.pi * np.sqrt(Ka)))))   # tanh profile of the symmetric wall (delta = 1/(pi sqrt K_a))
def acc2(u):
    lap = np.zeros_like(u); lap[1:-1] = (u[2:] - 2 * u[1:-1] + u[:-2]) / dx**2
    lam = np.sin(np.pi * u / 2)**2
    return lap - 0.5 * np.pi * np.sin(np.pi * u) * Wp2(lam)
v = 0.5 * dt * acc2(u)
ts2, Ps2, Xs2 = [], [], []
t = 0.0
for k in range(int(8.0 / dt)):
    u = u + dt * v; u[0], u[-1] = 1.0, 0.0
    a = acc2(u); v = v + dt * a; t += dt
    if k % 50 == 0:
        ut = v - 0.5 * dt * a; ux = np.gradient(u, dx)
        Ps2.append(-simpson(ut * ux, x=xg)); ts2.append(t)
        Xs2.append(simpson(xg * ux**2, x=xg) / simpson(ux**2, x=xg))
ts2, Ps2, Xs2 = map(np.array, (ts2, Ps2, Xs2))
M2 = 2 / np.pi * np.sqrt(Ka)
vel2 = np.gradient(Xs2, ts2)
vr2 = lambda t: (hb * t / M2) / np.sqrt(1 + (hb * t / M2)**2)
P('   dP/dt = %.4f (expected -0.5) ; centroid |v|/c at t=0.5,1,2,4 : %.3f %.3f %.3f %.3f ; rigid: %.3f %.3f %.3f %.3f'
  % tuple([np.polyfit(ts2[ts2 > 0.3], Ps2[ts2 > 0.3], 1)[0]] + [abs(np.interp(t, ts2, vel2)) for t in (0.5, 1, 2, 4)]
          + [vr2(t) for t in (0.5, 1, 2, 4)]))

# (d) track D by a uniform proper gain
P('(d) degeneracy at the wall (rho = 0, field of the MW charge) needs a uniform gain c(r) = PI0/2 + U1(q)/4piG')
cfond = 0.5 - 1 / 25.1
for R in (200, 250, 300, 400, 500, 700):
    q = G * N_MW / R**2
    P('   R=%4d kpc : c_deg = %.3f PI0  (+ Laplace 2 sigma_c/R = %.2f)   fond bound %.3f PI0' %
      (R, 0.5 + U1(q) / FOURPIG / PI0, 2 * sig_c * ELL / R, cfond))
P('   even far from any galaxy c_deg -> 0.5 PI0 > 0.46 PI0 : the fond (sigma*^2 rhobar = PI0/25.1) would polarise.')

# (e) snowplow and Peierls
Pm = mw_law_profile()
rho_ex = np.interp(REX - 1, Pm['r'], Pm['rho'])
P('(e) snowplow recoil sqrt(F/rho(r_ex)), rho(r_ex) = %.3e Msun/kpc^3' % rho_ex)
for F in (1.6, 13.0, 55.0, 76.0):
    P('   F = %5.1f PI0 -> v = %.0f km/s' % (F, np.sqrt(F * PI0 / rho_ex)))
for dpitch, name in ((0.316, 'sqrt(kappa)'), (1.6e-38, 'Planck (kpc)')):
    P('   Peierls-Nabarro: exp(-pi^2 delta/d) with delta = ell/pi, d = %s : exponent = %.3g' % (name, -np.pi**2 * ELL / np.pi / dpitch))

# (f) Q4
P('(f) Q4: symmetric anisotropy for a given width (K_u fixed)')
for w in (300, 400, 500, 600):
    P('   w = %d kpc : K_a = K_u/w^2 (Lilley width pi delta) = %.2f PI0 ; 10-90%% width -> K_a = %.2f PI0'
      % (w, (ELL / w)**2, (2 * np.arctanh(0.8) / np.pi * ELL / w)**2))
P('   triplet with barrier 2K_a lam(1-lam): birth 1+2k, coexistence 1/2, return 1/4-2k (k = K_a/PI0)')
for k in (0.1, 0.34, 1.35):
    P('   k=%.2f : %.2f : 0.50 : %.2f' % (k, 1 + 2 * k, 0.25 - 2 * k))


def hardy_lowest(V, Rt, c0, rc=0.0, n=4000):
    """lowest eigenvalue of -K (psi''+2psi'/r) + (pi^2/2)(c0 - sig^2 rho) psi for an isothermal halo
    rho = V^2/(4 pi G (r^2 + rc^2)) truncated at Rt ; Dirichlet at 6 Rt ; units kpc, energies Msun(km/s)^2/kpc^3"""
    rmax = 6 * Rt
    h = rmax / (n + 1)
    r = h * np.arange(1, n + 1)
    rho = np.where(r < Rt, V**2 / (4 * np.pi * G * (r**2 + rc**2)), 0.0)
    pot = (np.pi**2 / 2) * (c0 - SIGS**2 * rho)
    d = 2 * KU / h**2 + pot
    e = -KU / h**2 * np.ones(n - 1)
    w = eigh_tridiagonal(d, e, select='i', select_range=(0, 0))[0][0]
    return w


def vcrit(Rt, c0, rc=0.0):
    lo, hi = 1.0, 200.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if hardy_lowest(mid, Rt, c0, rc) < 0: hi = mid
        else: lo = mid
    return 0.5 * (lo + hi)


P('   Hardy threshold V_crit of a cored (r_c = 0.3 kpc) isothermal halo truncated at R_t (V_inf = %.2f km/s):' % V_inf())
for Rt in (2.0, 5.0, 20.0):
    v1 = vcrit(Rt, PI0, 0.3); v2 = vcrit(Rt, PI0 * (1 + 2 * 1.35), 0.3)
    P('   R_t=%5.1f kpc : V_crit(c0=PI0) = %.3f ; V_crit(c0=PI0+2K_a, K_a=1.35 PI0) = %.3f km/s ; shift %.1e'
      % (Rt, v1, v2, v2 / v1 - 1))

open('/home/claude/gkr/dossier_1234/V/v2_trackD_out.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
