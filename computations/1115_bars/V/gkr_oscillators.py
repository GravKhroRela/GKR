#!/usr/bin/env python3
"""1115 V (torque from absorbed energy, T = P/Omega_p: the local anchors are not
rotation invariant, so L_z of the anchored model is not the right diagnostic)
 -- check of the analytic resonant-absorption torque: the GKR charge as a
cold continuum of anisotropic oscillators (omega_par along r_hat0, omega_perp across),
self-gravity compensated by the support (1108), driven by the same bar, bar force
evaluated at the displaced position (finite-amplitude). Usage: <round|sph> <sched> <A> <N>"""
import sys, pickle, time
import numpy as np
from lib1115 import G, GYR, Phi2, dPhi2, Vp, Vpp

use, sched, AMP, N = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
RCR, VCB, OMP = 6.6, 229.0, 35.5
K = AMP * VCB ** 2 / 2
pr = pickle.load(open("mw_profiles.pkl", "rb"))["E (Rd 2.4, Sthin 33, bulge 1.5e10)"]
rr = pr["r"]; q = pr["q"]
KF = float(sys.argv[5]) if len(sys.argv) > 5 else 2.0
GAM = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0     # damping rate (km/s/kpc) mimicking dissipation
if use == "sheet":
    Sig = np.maximum(pr["Sigma_layer"], 0)
    wpar2 = 2 * np.pi * G * Sig * (KF / rr) * Vpp(q); wperp2 = 2 * np.pi * G * Sig * (KF / rr) * Vp(q) / q
    rho = Sig / rr          # so that rho r^2 -> Sigma R (2D mass weight)
else:
    rho = pr["rho_round"] if use == "round" else pr["rho_sph"]
    wpar2 = 4 * np.pi * G * rho * Vpp(q); wperp2 = 4 * np.pi * G * rho * Vp(q) / q
rng = np.random.default_rng(3)
# sample shells 1 - 12 kpc (resonances inside); mass weights rho r^2
r_s = np.linspace(1.0, 12.0, 4000)
pdf = np.interp(r_s, rr, rho) * r_s ** 2; cdf = np.cumsum(pdf); cdf /= cdf[-1]
M = np.trapezoid(4 * np.pi * pdf, r_s) if use != "sheet" else np.trapezoid(2 * np.pi * pdf, r_s)
n = N // 2
r0 = np.interp(rng.random(n), cdf, r_s)
ct = (2 * rng.random(n) - 1) * (use != "sheet"); ph = 2 * np.pi * rng.random(n); st = np.sqrt(1 - ct ** 2)
X0 = r0[:, None] * np.stack([st * np.cos(ph), st * np.sin(ph), ct], 1)
Rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]])
X0 = np.vstack([X0, X0 @ Rot.T]); mp = M / len(X0)
R0 = np.linalg.norm(X0, axis=1); n0 = X0 / R0[:, None]
W1 = np.interp(R0, rr, wpar2); W2 = np.interp(R0, rr, wperp2)
X = X0.copy(); V = np.zeros_like(X)
def bar(X, alpha, amp):
    r = np.linalg.norm(X, axis=1) + 1e-6
    ca, sa = np.cos(alpha), np.sin(alpha)
    xp = ca * X[:, 0] + sa * X[:, 1]; yp = -sa * X[:, 0] + ca * X[:, 1]
    P2 = Phi2(r, K, RCR); dP2 = dPhi2(r, K, RCR)
    h = P2 / r ** 2; hp = (dP2 - 2 * P2 / r) / r ** 2; Q = xp ** 2 - yp ** 2
    axp = 2 * h * xp; ayp = -2 * h * yp
    a = np.empty_like(X)
    a[:, 0] = -(hp * Q * X[:, 0] / r + ca * axp - sa * ayp)
    a[:, 1] = -(hp * Q * X[:, 1] / r + sa * axp + ca * ayp)
    a[:, 2] = -(hp * Q * X[:, 2] / r)
    return amp * a
def acc(X, alpha, amp, V=None):
    xi = X - X0; xr = np.sum(xi * n0, 1)
    fb = bar(X, alpha, amp)
    a = fb - W1[:, None] * xr[:, None] * n0 - W2[:, None] * (xi - xr[:, None] * n0)
    if GAM > 0 and V is not None:
        a -= GAM * V
    return a, fb
TEND = 1.5 * GYR; TG = 0.3 * GYR; dt = 0.0002 * GYR; nst = int(TEND / dt)
Om = (lambda t: OMP) if sched == "const" else (lambda t: OMP + 4.5 * (TEND - t) / GYR)
amp = lambda t: 1.0 if t > TG else 0.5 * (1 - np.cos(np.pi * t / TG))
t = 0.0; alpha = 0.0; a, fb = acc(X, alpha, 0.0, V); rec = []; Wk = 0.0
for s in range(nst):
    Wk += 0.5 * dt * mp * np.sum(fb * V)
    V += 0.5 * dt * a; X += dt * V; alpha += Om(t + 0.5 * dt) * dt; t += dt
    a, fb = acc(X, alpha, amp(t), V); V += 0.5 * dt * a
    Wk += 0.5 * dt * mp * np.sum(fb * V)
    if s % 100 == 0 or s == nst - 1:
        xi = X - X0; xr = np.sum(xi * n0, 1); xt2 = np.sum(xi ** 2, 1) - xr ** 2
        E = mp * np.sum(0.5 * np.sum(V ** 2, 1) + 0.5 * W1 * xr ** 2 + 0.5 * W2 * xt2)
        rec.append((t / GYR, Om(t), Wk, np.sqrt(np.mean(np.sum(xi ** 2, 1)))))
rec = np.array(rec)
I = 1.24 * 4 * K * RCR ** 3 / (3 * G)
out = [f"GKR oscillators [{use}] sched={sched} A={AMP} N={len(X)} M(1-12kpc)={M:.2e} kfac={KF} damping={GAM} (torque = bar work rate / Omega_p)"]
for (ta, tb) in [(0.3, 0.6), (0.6, 0.9), (0.9, 1.2), (1.2, 1.5)]:
    m = (rec[:, 0] >= ta) & (rec[:, 0] <= tb)
    c = np.polyfit(rec[m, 0] * GYR, rec[m, 2], 1)[0] / np.mean(rec[m, 1])   # T = P / Omega_p (Jacobi)
    out.append(f"  t {ta:.1f}-{tb:.1f}  Om_p {Om(ta*GYR):.1f}->{Om(tb*GYR):.1f}: torque(P/Om) {c:.2e} -> dOm/dt {-c/I*GYR:.1f} km/s/kpc/Gyr ; rms xi {rec[m,3][-1]:.2f} kpc")
print("\n".join(out))
open(f"out_gkrosc_{use}_{sched}_A{AMP}_k{KF}_g{GAM}.txt", "w").write("\n".join(out) + "\n")
