"""Q2, Q4, Q5 - 2D periodic test of the dynamical rotor sector at lambda = 1 (compact slice, no boundary).

Units: 4 pi G = 1, kappa = 1, c = 1, a0 = 1. Then the covariant cohesion gives the rotor kinetic term (kappa/2)|dX/dt|^2,
rotor transverse gap omega_r = c/sqrt(kappa) = 1, and Newtonian gravity of a mass density m gives grad Phi = -(P of m).
Charge prescribed (rho - rhobar = Gaussian blobs, static or on circular orbits); P_c = -grad Lap^-1 (rho - rhobar).

Energy functional for the vacuum polarization P_v (gravity of charge + vacuum charge eliminated on shell, Phi is a constraint):
    E = int [ (kappa/2)|dP_v/dt + dP_c/dt|^2 + (kappa/2)|grad X|^2 + U1(|X|) - (1/2)|X_L|^2 + E_obstacle ],  X = P_v + P_c,
X_L the longitudinal part of X (P_c + P_v,L). The -(1/2)|X_L|^2 is the Newtonian energy of (charge + vacuum charge).
Branch n_vac = -div P_v = 0 : P_v transverse (spectral projection).  Obstacle n_vac >= 0 : penalty (M/2) int min(0, n_vac)^2.

Checks:
 (a) Q2: the static Etage-II solution (relaxation over transverse P_v) is a fixed point of the dynamics; free motion about it
     oscillates with omega >= c/sqrt(kappa) and averages to it.
 (b) Q4: compensation residual (linear part of support + own gravity) on the branch, at all times; adiabatic lag of P_v
     behind a moving charge, scaling as (Omega sqrt(kappa)/c)^2.
 (c) Q5: see v2b_obstacle.py.
"""
import numpy as np

N, L = 96, 30.0
dx = L / N
k1 = 2 * np.pi * np.fft.fftfreq(N, d=dx)
KX, KY = np.meshgrid(k1, k1, indexing='ij')
K2 = KX**2 + KY**2
K2s = np.where(K2 == 0, 1.0, K2)
x1 = (np.arange(N) + 0.5) * dx
XX, YY = np.meshgrid(x1, x1, indexing='ij')
A0 = 1.0
out = []
p = out.append


def fft(a): return np.fft.fft2(a)
def ifft(a): return np.real(np.fft.ifft2(a))


def grad(f):
    F = fft(f); return ifft(1j * KX * F), ifft(1j * KY * F)


def div(vx, vy):
    return ifft(1j * KX * fft(vx) + 1j * KY * fft(vy))


def lap(f): return ifft(-K2 * fft(f))


def proj(vx, vy):
    """returns (longitudinal, transverse) parts"""
    Fx, Fy = fft(vx), fft(vy)
    kd = (KX * Fx + KY * Fy) / K2s
    Lx, Ly = KX * kd, KY * kd
    Lx[0, 0] = 0; Ly[0, 0] = 0
    return (ifft(Lx), ifft(Ly)), (ifft(Fx - Lx), ifft(Fy - Ly))


def Pc_of(drho):
    """P_c = -grad phi_c, Lap phi_c = drho  (div P_c = -drho)"""
    F = fft(drho); F[0, 0] = 0
    phi = -F / K2s; phi[0, 0] = 0
    return ifft(-1j * KX * phi), ifft(-1j * KY * phi)


def dU1(pm):
    s = np.sqrt(np.clip(1 - pm / A0, 1e-12, None))
    return pm + 2 * pm * (1 / s - 1)


def U1(pm):
    s = np.sqrt(np.clip(1 - pm / A0, 1e-12, None))
    return 0.5 * pm**2 + A0**2 * (1 - s)**3 * (5 / 3 + s)


blobs0 = [(0.35, 0.0, 0.0, 2.0, 1.2), (0.25, 6.0, 2.0, 1.0, 1.8), (0.2, -5.0, -4.0, 1.5, 1.0)]  # amp, x, y, sx, sy


def drho_of(t, Om):
    f = np.zeros_like(XX)
    for a, x0, y0, sx, sy in blobs0:
        ang = Om * t
        xc = L / 2 + x0 * np.cos(ang) - y0 * np.sin(ang)
        yc = L / 2 + x0 * np.sin(ang) + y0 * np.cos(ang)
        dxp = (XX - xc + L / 2) % L - L / 2
        dyp = (YY - yc + L / 2) % L - L / 2
        f += a * np.exp(-0.5 * (dxp / sx)**2 - 0.5 * (dyp / sy)**2)
    return f - f.mean()


def force(Pvx, Pvy, Pcx, Pcy, M=None):
    """-dE/dP_v (static part)"""
    Xx, Xy = Pvx + Pcx, Pvy + Pcy
    pm = np.sqrt(Xx**2 + Xy**2) + 1e-300
    g = dU1(pm) / pm
    (XLx, XLy), _ = proj(Xx, Xy)
    fx = -(g * Xx - XLx - lap(Xx))
    fy = -(g * Xy - XLy - lap(Xy))
    if M is not None:
        nvac = -div(Pvx, Pvy)
        m = np.minimum(nvac, 0.0)
        gx, gy = grad(M * m)
        fx -= gx; fy -= gy
    return fx, fy


def energy(Pvx, Pvy, Vx, Vy, Pcx, Pcy, M=None):
    Xx, Xy = Pvx + Pcx, Pvy + Pcy
    pm = np.sqrt(Xx**2 + Xy**2)
    (XLx, XLy), _ = proj(Xx, Xy)
    gx1, gy1 = grad(Xx); gx2, gy2 = grad(Xy)
    e = 0.5 * (Vx**2 + Vy**2) + 0.5 * (gx1**2 + gy1**2 + gx2**2 + gy2**2) + U1(pm) - 0.5 * (XLx**2 + XLy**2)
    if M is not None:
        e += 0.5 * M * np.minimum(-div(Pvx, Pvy), 0.0)**2
    return e.sum() * dx**2


def static_solve(Pcx, Pcy, Pv0=None, tol=1e-11, itmax=20000):
    Pvx, Pvy = (np.zeros_like(Pcx), np.zeros_like(Pcy)) if Pv0 is None else Pv0
    pre = 1.0 / (1.0 + K2)
    for it in range(itmax):
        fx, fy = force(Pvx, Pvy, Pcx, Pcy)
        _, (fTx, fTy) = proj(fx, fy)
        res = np.sqrt((fTx**2 + fTy**2).mean())
        if res < tol: break
        Pvx += 0.9 * ifft(pre * fft(fTx)); Pvy += 0.9 * ifft(pre * fft(fTy))
    return Pvx, Pvy, res, it


def rms(a, b): return np.sqrt((a**2 + b**2).mean())


# ---------------- (a) static limit -------------------------------------------------------------
p("== (a) Q2: static limit. Charge = three anisotropic blobs, max|P_c| (units a0/4piG) shown ==")
Pcx, Pcy = Pc_of(drho_of(0.0, 0.0))
p(f"max |P_c| = {np.sqrt(Pcx**2 + Pcy**2).max():.3f} a0/4piG ; grid {N}^2, L = {L} sqrt(kappa)")
Psx, Psy, res, it = static_solve(Pcx, Pcy)
p(f"Etage-II static solution (transverse P_v): residual {res:.2e} after {it} iterations ; rms P_v,T = {rms(Psx, Psy):.4e}"
  f" vs rms P_c = {rms(Pcx, Pcy):.4e}  (P_v,T != 0 : non-spherical source)")
fx, fy = force(Psx, Psy, Pcx, Pcy)
_, (fTx, fTy) = proj(fx, fy)
p(f"dynamic equation at rest, kappa d2P_v/dt2 = Proj_T[force] : rms = {rms(fTx, fTy):.2e} (fixed point)")
# free motion from P_v = 0 (off equilibrium) with the covariant inertia
dt = 0.05
Pvx, Pvy = np.zeros_like(Pcx), np.zeros_like(Pcy)
Vx, Vy = np.zeros_like(Pcx), np.zeros_like(Pcy)
E0 = energy(Pvx, Pvy, Vx, Vy, Pcx, Pcy)
nsteps = int(150 / dt)
acc_x, acc_y, nacc = np.zeros_like(Pcx), np.zeros_like(Pcy), 0
probe = []
fx, fy = force(Pvx, Pvy, Pcx, Pcy); _, (ax, ay) = proj(fx, fy)
for n in range(nsteps):
    Vx += 0.5 * dt * ax; Vy += 0.5 * dt * ay
    Pvx += dt * Vx; Pvy += dt * Vy
    fx, fy = force(Pvx, Pvy, Pcx, Pcy); _, (ax, ay) = proj(fx, fy)
    Vx += 0.5 * dt * ax; Vy += 0.5 * dt * ay
    if n * dt > 30:
        acc_x += Pvx; acc_y += Pvy; nacc += 1
    probe.append(Pvx[N // 2 + 5, N // 2] - Psx[N // 2 + 5, N // 2])
E1 = energy(Pvx, Pvy, Vx, Vy, Pcx, Pcy)
p(f"free motion from P_v = 0, t = 0..150 sqrt(kappa)/c, dt = {dt}: energy drift {abs(E1 - E0) / abs(E0):.2e}")
p(f"time average of P_v (t > 30) vs static solution: rms difference / rms static = {rms(acc_x / nacc - Psx, acc_y / nacc - Psy) / rms(Psx, Psy):.3f}"
  "  (residual oscillation with omega >= 1; finite averaging window)")
pr = np.array(probe)
spec = np.abs(np.fft.rfft(pr - pr.mean()))
fr = 2 * np.pi * np.fft.rfftfreq(len(pr), d=dt)
p(f"dominant angular frequency of the probe oscillation: {fr[np.argmax(spec[1:]) + 1]:.3f} c/sqrt(kappa)"
  f"  (gap >= 1 expected; U1'/p >= 1 and U1'' >= 1)")

# ---------------- (b) Q4: compensation and adiabatic lag ---------------------------------------
p("\n== (b) Q4: moving charge (blobs on circular orbits, angular frequency Om), branch n_vac = 0 ==")
p("linear compensation residual on the branch: own gravity (+P_c in these units) + linear support (-(P_c + P_v,L))"
  " = -P_v,L = 0 identically (P_v transverse) ; checked numerically below")
for Om in [0.01, 0.02, 0.04, 0.08]:
    dt = 0.05
    t = 0.0
    Pcx, Pcy = Pc_of(drho_of(0.0, Om))
    Psx, Psy, _, _ = static_solve(Pcx, Pcy)
    eps = 0.5
    Pcm = Pc_of(drho_of(-eps, Om)); Pcp = Pc_of(drho_of(eps, Om))
    Smx, Smy, _, _ = static_solve(*Pcm, Pv0=(Psx.copy(), Psy.copy()))
    Spx, Spy, _, _ = static_solve(*Pcp, Pv0=(Psx.copy(), Psy.copy()))
    Pvx, Pvy = Psx.copy(), Psy.copy()
    Vx, Vy = (Spx - Smx) / (2 * eps), (Spy - Smy) / (2 * eps)
    fx, fy = force(Pvx, Pvy, Pcx, Pcy); _, (ax, ay) = proj(fx, fy)
    T = 2 * np.pi / Om * 0.25
    nsteps = int(T / dt)
    for n in range(nsteps):
        Vx += 0.5 * dt * ax; Vy += 0.5 * dt * ay
        Pvx += dt * Vx; Pvy += dt * Vy
        t += dt
        Pcx, Pcy = Pc_of(drho_of(t, Om))
        fx, fy = force(Pvx, Pvy, Pcx, Pcy); _, (ax, ay) = proj(fx, fy)
        Vx += 0.5 * dt * ax; Vy += 0.5 * dt * ay
    S2x, S2y, _, _ = static_solve(Pcx, Pcy, Pv0=(Pvx.copy(), Pvy.copy()))
    (PLx, PLy), _ = proj(Pvx, Pvy)
    lag = rms(Pvx - S2x, Pvy - S2y) / rms(S2x, S2y)
    p(f"Om = {Om:5.2f} c/sqrt(kappa): |P_v - P_v,static(t)| / |P_v,static| = {lag:.3e} ; lag/Om^2 = {lag / Om**2:.3f} ;"
      f" rms P_v,L / rms P_c = {rms(PLx, PLy) / rms(Pcx, Pcy):.1e}")

# (c) Q5 moved to v2b_obstacle.py (smaller grid, smaller time step for the stiff penalty)

open('/home/claude/gkr/dossier_1236/V/v2_dyn2d_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
