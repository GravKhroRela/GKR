"""Q5 - the dynamical obstacle n_vac = -div P_v >= 0 on a compact slice (periodic box, lambda = 1).

Same units and energy as v2_dyn2d.py (4 pi G = kappa = c = a0 = 1), coarser grid so that the stiff penalty can be
integrated with a stable time step.  The inequality is imposed ONLY as a one-sided penalty (M/2) int min(0, n_vac)^2;
nothing forces n_vac = 0 a priori.  Kinematic identity on a compact slice: int n_vac = 0 at every time.
Expectation [D]: n_vac >= 0 and int n_vac = 0 => n_vac = 0 identically; with a finite penalty, n_vac -> 0 as M grows,
energy conserved (the contact is never released: no impact, no restitution law needed, no dissipation).
"""
import numpy as np

N, L = 48, 30.0
dx = L / N
k1 = 2 * np.pi * np.fft.fftfreq(N, d=dx)
KX, KY = np.meshgrid(k1, k1, indexing='ij')
K2 = KX**2 + KY**2
K2s = np.where(K2 == 0, 1.0, K2)
x1 = (np.arange(N) + 0.5) * dx
XX, YY = np.meshgrid(x1, x1, indexing='ij')
out = []
p = out.append


def fft(a): return np.fft.fft2(a)
def ifft(a): return np.real(np.fft.ifft2(a))
def grad(f):
    F = fft(f); return ifft(1j * KX * F), ifft(1j * KY * F)
def div(vx, vy): return ifft(1j * KX * fft(vx) + 1j * KY * fft(vy))
def lap(f): return ifft(-K2 * fft(f))
def projL(vx, vy):
    Fx, Fy = fft(vx), fft(vy)
    kd = (KX * Fx + KY * Fy) / K2s
    Lx, Ly = KX * kd, KY * kd; Lx[0, 0] = 0; Ly[0, 0] = 0
    return ifft(Lx), ifft(Ly)
def Pc_of(drho):
    F = fft(drho); F[0, 0] = 0
    phi = -F / K2s; phi[0, 0] = 0
    return ifft(-1j * KX * phi), ifft(-1j * KY * phi)
def dU1(pm):
    s = np.sqrt(np.clip(1 - pm, 1e-12, None)); return pm + 2 * pm * (1 / s - 1)
def U1(pm):
    s = np.sqrt(np.clip(1 - pm, 1e-12, None)); return 0.5 * pm**2 + (1 - s)**3 * (5 / 3 + s)


f = np.zeros_like(XX)
for a, x0, y0, sx, sy in [(0.35, 0.0, 0.0, 2.0, 1.2), (0.25, 6.0, 2.0, 1.2, 1.8), (0.2, -5.0, -4.0, 1.5, 1.2)]:
    f += a * np.exp(-0.5 * ((XX - L / 2 - x0) / sx)**2 - 0.5 * ((YY - L / 2 - y0) / sy)**2)
drho = f - f.mean()
Pcx, Pcy = Pc_of(drho)


def force(Pvx, Pvy, M):
    Xx, Xy = Pvx + Pcx, Pvy + Pcy
    pm = np.sqrt(Xx**2 + Xy**2) + 1e-300
    g = dU1(pm) / pm
    XLx, XLy = projL(Xx, Xy)
    fx = -(g * Xx - XLx - lap(Xx)); fy = -(g * Xy - XLy - lap(Xy))
    if M > 0:
        m = np.minimum(-div(Pvx, Pvy), 0.0)
        gx, gy = grad(M * m); fx -= gx; fy -= gy
    return fx, fy


def energy(Pvx, Pvy, Vx, Vy, M):
    Xx, Xy = Pvx + Pcx, Pvy + Pcy
    pm = np.sqrt(Xx**2 + Xy**2)
    XLx, XLy = projL(Xx, Xy)
    a, b = grad(Xx); c_, d = grad(Xy)
    e = 0.5 * (Vx**2 + Vy**2) + 0.5 * (a**2 + b**2 + c_**2 + d**2) + U1(pm) - 0.5 * (XLx**2 + XLy**2)
    e += 0.5 * M * np.minimum(-div(Pvx, Pvy), 0.0)**2
    return e.sum() * dx**2


kmax = np.sqrt(K2.max())
p(f"grid {N}^2, L = {L}, max|P_c| = {np.sqrt(Pcx**2 + Pcy**2).max():.3f}, int|rho - rhobar| = {np.abs(drho).sum() * dx**2:.3f}")
p("\n-- static obstacle problem (gradient flow on the full P_v with the one-sided penalty) --")
for M in [10.0, 100.0, 1000.0, 1e4]:
    Pvx, Pvy = np.zeros_like(Pcx), np.zeros_like(Pcy)
    pre = 1.0 / (1.0 + (1 + M) * K2)
    for it in range(40000):
        fx, fy = force(Pvx, Pvy, M)
        Pvx += 0.5 * ifft(pre * fft(fx)); Pvy += 0.5 * ifft(pre * fft(fy))
        if it % 200 == 0 and np.sqrt((fx**2 + fy**2).mean()) < 1e-10: break
    nv = -div(Pvx, Pvy)
    p(f"M = {M:8.0f}: max n_vac = {nv.max():.3e}, min n_vac = {nv.min():.3e},"
      f" int|n_vac|/int|rho-rhobar| = {np.abs(nv).sum() / np.abs(drho).sum():.3e}, residual {np.sqrt((fx**2 + fy**2).mean()):.1e}")

p("\n-- dynamics (covariant inertia), start P_v = 0, V = 0, t in [0, 30] sqrt(kappa)/c, leapfrog --")
for M in [0.0, 30.0, 300.0, 3000.0]:
    om = np.sqrt(1 + M) * kmax + 3.0
    dt = 0.3 / om
    Pvx, Pvy = np.zeros_like(Pcx), np.zeros_like(Pcy)
    Vx, Vy = np.zeros_like(Pcx), np.zeros_like(Pcy)
    E0 = energy(Pvx, Pvy, Vx, Vy, M)
    fx, fy = force(Pvx, Pvy, M)
    nmax, nmin, l1, emax = 0.0, 0.0, 0.0, 0.0
    nsteps = int(30.0 / dt)
    for n in range(nsteps):
        Vx += 0.5 * dt * fx; Vy += 0.5 * dt * fy
        Pvx += dt * Vx; Pvy += dt * Vy
        fx, fy = force(Pvx, Pvy, M)
        Vx += 0.5 * dt * fx; Vy += 0.5 * dt * fy
        if n % max(1, nsteps // 300) == 0:
            nv = -div(Pvx, Pvy)
            nmax = max(nmax, nv.max()); nmin = min(nmin, nv.min())
            l1 = max(l1, np.abs(nv).sum() / np.abs(drho).sum())
            emax = max(emax, abs(energy(Pvx, Pvy, Vx, Vy, M) - E0))
    p(f"M = {M:6.0f} (dt = {dt:.1e}, {nsteps} steps): max_t max n_vac = {nmax:.3e}, max_t min n_vac = {nmin:.3e},"
      f" max_t int|n_vac|/int|rho-rhobar| = {l1:.3e}, int n_vac(t_end) = {(-div(Pvx, Pvy)).sum() * dx**2:.1e},"
      f" max energy error / |E0| = {emax / abs(E0):.1e}")
p("-> M = 0: no obstacle, the vacuum charge grows (both signs) to cancel the nonlinear support energy."
  " With the one-sided obstacle only, n_vac -> 0 as M grows, in statics and in dynamics, with conserved energy [N]."
  " Reason [D]: int n_vac = 0 on a compact slice (or a bounded domain with P_v = 0 outside), so n_vac >= 0 forces n_vac = 0:"
  " the contact set is the whole domain at all times; no release, no impact, no dissipation.")

open('/home/claude/gkr/dossier_1236/V/v2b_obstacle_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
