"""1227 / V - Q4: does a Berry (precession) term hold a pressed wall?  1D chain, K = k_a = 1 (wall width w = 1), pressure F.
Predictions [D] (collective coordinates X, psi; p_psi = 2 s_B X per unit area):
  s_B = 0               : wall accelerates (no holding)
  s_B > 0, Gamma = 0    : X oscillates, mean shift F I_psi/(4 s_B^2), max F I_psi/(2 s_B^2), I_psi = 2 w I ; <psi_dot> = F/(2 s_B)
  Gamma > 0 (Berry dom.): Bloch oscillation, half amplitude E_perp/F, E_perp = Gamma pi w ; no drift
  damping alpha         : drift  X_dot ~ alpha w_psi F / (2 s_B (2 + alpha^2 w_psi / w)),  w_psi = 2 w
  uniform mode at an energy maximum (E' < 0): gyroscopically stable iff s_B^2 > 2 I |E'|
"""
import numpy as np
from lib1227 import Chain, bloch_wall

K, ka, F = 1.0, 1.0, 0.05


def make_dV(F, Gam):
    def dVdn(n):
        return np.stack([-Gam + 0 * n[0], 0 * n[1], -ka * n[2] - F / 2])
    return dVdn


def run(sB, I, Gam=0.0, alpha=0.0, T=100.0, dt=0.01, L=20.0, dx=0.1, every=50):
    x = np.arange(-L, L + 1e-9, dx)
    ch = Chain(x, sB, I, K, make_dV(F, Gam), alpha)
    n = bloch_wall(x); v = np.zeros_like(n)
    # relax the wall without pressure first (short, damped), so the start is the static profile with Gamma
    ch0 = Chain(x, max(sB, 0.0), I, K, make_dV(0.0, Gam), alpha=5.0 / max(sB, 1e-9) if sB > 0 else 0.0)
    if Gam > 0:
        for _ in range(int(20 / dt)):
            n, v = ch0.step(n, v, dt)
        v[:] = 0
    X0, _ = ch.wall(n)
    ts, Xs, Ps = [], [], []
    for k in range(int(T / dt)):
        if k % every == 0:
            X, p = ch.wall(n); ts.append(k * dt); Xs.append(X - X0); Ps.append(p)
        n, v = ch.step(n, v, dt)
    return np.array(ts), np.array(Xs), np.unwrap(np.array(Ps))


print("A. s_B = 0 (current model: second-order dynamics only), I = 1, F = 0.05")
t, X, P = run(0.0, 1.0, T=40.0)
for tt in (10, 20, 30, 39.5):
    i = np.argmin(abs(t - tt)); print(f"   t = {t[i]:5.1f}  X - X0 = {X[i]:8.3f}   (rigid estimate -F t^2/(2 M_w), M_w = 2 I/w: {-F*t[i]**2/4:8.3f})")

print("\nB. Berry term, Gamma = 0, I = 1 : X bounded?  predicted mean shift -F I_psi/(4 s_B^2), extremum -F I_psi/(2 s_B^2), I_psi = 2")
for sB in (0.5, 1.0, 2.0):
    t, X, P = run(sB, 1.0, T=150.0)
    rate = np.polyfit(t[len(t)//3:], P[len(t)//3:], 1)[0]
    print(f"   s_B = {sB}: X in [{X.min():7.4f}, {X.max():7.4f}], mean {X[len(X)//3:].mean():7.4f} "
          f"(pred mean {-F*2/(4*sB**2):7.4f}, min {-F*2/(2*sB**2):7.4f}); |psi_dot| = {abs(rate):.5f} (pred F/2s_B = {F/(2*sB):.5f})")

print("\nC. Berry-dominated (I = 0.05, s_B = 1) with transverse field Gamma: Bloch oscillation, no drift")
for Gam in (0.005, 0.01):
    t, X, P = run(1.0, 0.05, Gam=Gam, T=260.0, dt=0.004, every=100)
    half = 0.5 * (X.max() - X.min())
    drift = np.polyfit(t, X, 1)[0]
    print(f"   Gamma = {Gam}: half amplitude of X = {half:.3f} (pred E_perp/F = Gamma*pi/F = {Gam*np.pi/F:.3f}); "
          f"linear drift {drift:+.2e} per unit time; psi turned {abs(P[-1]-P[0])/(2*np.pi):.2f} times")

print("\nD. damping alpha (s_B = 1, I = 1, Gamma = 0): drift")
for al in (0.02, 0.05, 0.1):
    t, X, P = run(1.0, 1.0, alpha=al, T=200.0)
    vd = np.polyfit(t[len(t)//2:], X[len(t)//2:], 1)[0]
    print(f"   alpha = {al}: X_dot = {vd:+.5f}   (pred -alpha*2*F/(2*s_B*(2+2alpha^2)) = {-al*2*F/(2*(2+2*al**2)):+.5f})")

print("\nE. uniform mode at an energy maximum (V = E' lam, E' < 0), single pseudo-spin, I = 1: max lam reached from lam0 = 1e-4")
def single(sB, Ep, I=1.0, T=400.0, dt=0.002):
    th0 = 2 * np.arcsin(1e-2)
    n = np.array([np.sin(th0), 0, np.cos(th0)]); v = np.zeros(3); lm = 0
    for _ in range(int(T / dt)):
        def acc(n, v):
            h = np.array([0, 0, Ep / 2.0])            # -dV/dn with V = E'(1-n_z)/2
            hp = h - n.dot(h) * n
            return (sB * np.cross(n, v) + hp) / I - v.dot(v) * n
        k1v = acc(n, v); k1n = v
        k2v = acc(n + dt/2*k1n, v + dt/2*k1v); k2n = v + dt/2*k1v
        k3v = acc(n + dt/2*k2n, v + dt/2*k2v); k3n = v + dt/2*k2v
        k4v = acc(n + dt*k3n, v + dt*k3v); k4n = v + dt*k3v
        n = n + dt/6*(k1n+2*k2n+2*k3n+k4n); v = v + dt/6*(k1v+2*k2v+2*k3v+k4v)
        n /= np.linalg.norm(n); v -= n.dot(v) * n
        lm = max(lm, (1 - n[2]) / 2)
    return lm
Ep = -0.5
for sB in (0.8, 0.95, 1.05, 1.3):
    print(f"   s_B^2/(2 I |E'|) = {sB**2/(2*abs(Ep)):.3f}: max lam = {single(sB, Ep):.4f}")
