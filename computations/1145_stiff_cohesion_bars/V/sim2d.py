#!/usr/bin/env python3
"""1145 V -- time-dependent, finite-amplitude test of the 'radiating resonance' with cohesion.
Equatorial-plane (R, phi) model of the round part of the charge (model E): displacement field
xi(R0, phi0) (Cartesian components) of anchored anisotropic oscillators (w_par along R_hat,
w_perp across, as in 1115 V), coupled by the cohesion operator (1/rho) div(rho c^2 grad xi_i),
c^2 = 4 pi G rho kappa (form A), plus an extra (l2_extra) c^2/R^2 term to mimic the 3D angular
gradient (l = 2: 6/R^2 instead of the in-plane m-structure).  Bar force (Chiba-Schoenrich,
midplane) evaluated at the DISPLACED position (finite amplitude, as 1115).  Sweeping bar as
1115 V gkr_oscillators (dOm/dt = -4.5 km/s/kpc/Gyr, ending at 35.5).  Small damping eps and
an outer sponge absorb the outgoing waves.  Torque = bar work rate / Omega_p.
Usage: sim2d.py <kappa> <A> [NR=900] [NF=48] [TEND_Gyr=1.5] [eps_frac=0.002] [l2_extra=2]"""
import sys, time
import numpy as np
from lib1145 import *

kap = float(sys.argv[1]); AMP = float(sys.argv[2])
NR = int(sys.argv[3]) if len(sys.argv) > 3 else 900
NF = int(sys.argv[4]) if len(sys.argv) > 4 else 48
TENDG = float(sys.argv[5]) if len(sys.argv) > 5 else 1.5
EPSF = float(sys.argv[6]) if len(sys.argv) > 6 else 0.002
L2X = float(sys.argv[7]) if len(sys.argv) > 7 else 2.0
MODE = sys.argv[8] if len(sys.argv) > 8 else "coupled"   # "local": no coupling, w0^2 += 6 c^2/R^2 (shifted local oscillators)
K = AMP * VC ** 2 / 2
R = np.linspace(0.5, 20.0, NR); dR = R[1] - R[0]
ph = (np.arange(NF) + 0.5) * np.pi / NF; dph = np.pi / NF
e = extend(PR[MODELS["E"]], R)
rho = e["rho_round"]
wp2, wt2, c2, _ = round_freqs(e, "A", kap)
Rg, Pg = np.meshgrid(R, ph, indexing="ij")
nx, ny = np.cos(Pg), np.sin(Pg)
X0 = Rg * nx; Y0 = Rg * ny
W1 = wp2[:, None] * np.ones_like(Rg); W2 = wt2[:, None] * np.ones_like(Rg)
C2 = c2[:, None]
if MODE == "local":
    W1 = W1 + 6 * C2 / Rg ** 2; W2 = W2 + 6 * C2 / Rg ** 2
    C2 = 0 * C2; c2 = 0 * c2
Ah = 0.5 * (rho[1:] * R[1:] * c2[1:] + rho[:-1] * R[:-1] * c2[:-1])[:, None]   # rho R c^2 at i+1/2
wR = (1.0 / (rho * R * dR ** 2))[:, None]
eps = EPSF * 2 * OMP + 1.0 * 2 * OMP * np.clip((R - 15.0) / 5.0, 0, 1) ** 2
EPS = eps[:, None]
mass = (rho * R * dR * dph)[:, None] * np.ones_like(Rg)      # 2D proxy weights (relative)
inner = (R < 12.0)[:, None] * np.ones_like(Rg)                # work counted inside 12 kpc only

def lap(f):
    """(1/(rho R)) d_R(rho R c^2 d_R f) + c^2/R^2 d_phi^2 f, Neumann in R at both ends,
    anti-periodic in phi (Cartesian components under rotation by pi)."""
    out = np.zeros_like(f)
    fl = Ah * (f[1:] - f[:-1])
    out[:-1] += fl; out[1:] -= fl
    out *= wR
    fp = np.concatenate([f[:, 1:], -f[:, :1]], axis=1)
    fm = np.concatenate([-f[:, -1:], f[:, :-1]], axis=1)
    out += C2 / Rg ** 2 * (fp - 2 * f + fm) / dph ** 2
    return out

def barF(x, y, alpha):
    r = np.sqrt(x * x + y * y) + 1e-9
    ca, sa = np.cos(alpha), np.sin(alpha)
    xp = ca * x + sa * y; yp = -sa * x + ca * y
    P2 = Phi2(r, K, RCR); dP2 = dPhi2(r, K, RCR)
    h = P2 / r ** 2; hp = (dP2 - 2 * P2 / r) / r ** 2; Q = xp ** 2 - yp ** 2
    axp = 2 * h * xp; ayp = -2 * h * yp
    fx = -(hp * Q * x / r + ca * axp - sa * ayp)
    fy = -(hp * Q * y / r + sa * axp + ca * ayp)
    return fx, fy

def acc(ux, uy, vx, vy, alpha, a_):
    xr = ux * nx + uy * ny
    fx, fy = barF(X0 + ux, Y0 + uy, alpha)
    fx *= a_; fy *= a_
    ax = fx - W1 * xr * nx - W2 * (ux - xr * nx) + lap(ux) - L2X * C2 / Rg ** 2 * ux - EPS * vx
    ay = fy - W1 * xr * ny - W2 * (uy - xr * ny) + lap(uy) - L2X * C2 / Rg ** 2 * uy - EPS * vy
    return ax, ay, fx, fy

TEND = TENDG * GYR; TG = 0.3 * GYR
cmax = np.sqrt(np.max(c2)) + 1e-9
dt = min(0.25 / np.sqrt(np.max(W1) + 4 * np.max(c2) * (1 / dR ** 2 + 1 / (R[0] * dph) ** 2 + 1)),
         0.0003 * GYR)
nst = int(TEND / dt)
Om = lambda t: OMP + 4.5 * (TEND - t) / GYR
amp = lambda t: 1.0 if t > TG else 0.5 * (1 - np.cos(np.pi * t / TG))
ux = np.zeros_like(Rg); uy = np.zeros_like(Rg); vx = np.zeros_like(Rg); vy = np.zeros_like(Rg)
t = 0.0; alpha = 0.0
ax, ay, fx, fy = acc(ux, uy, vx, vy, alpha, 0.0)
Wk = 0.0; rec = []; t0 = time.time()
for s in range(nst):
    Wk += 0.5 * dt * np.sum(mass * inner * (fx * vx + fy * vy))
    vx += 0.5 * dt * ax; vy += 0.5 * dt * ay
    ux += dt * vx; uy += dt * vy
    alpha += Om(t + 0.5 * dt) * dt; t += dt
    ax, ay, fx, fy = acc(ux, uy, vx, vy, alpha, amp(t))
    vx += 0.5 * dt * ax; vy += 0.5 * dt * ay
    Wk += 0.5 * dt * np.sum(mass * inner * (fx * vx + fy * vy))
    if s % 50 == 0 or s == nst - 1:
        xi = np.sqrt(ux ** 2 + uy ** 2)
        rec.append((t / GYR, Om(t), Wk, np.max(xi[R < 12]), np.sqrt(np.mean(xi[R < 8] ** 2))))
rec = np.array(rec)
out = [f"sim2d[{MODE}] kappa={kap} A={AMP} NR={NR} NF={NF} dt={dt:.2e} nst={nst} eps={EPSF} l2x={L2X} ({time.time()-t0:.0f}s)"]
for (ta, tb) in [(0.4, 0.8), (0.8, 1.2), (1.2, TENDG), (0.6, TENDG)]:
    m = (rec[:, 0] >= ta) & (rec[:, 0] <= tb)
    T = np.polyfit(rec[m, 0] * GYR, rec[m, 2], 1)[0] / np.mean(rec[m, 1])
    out.append(f"  t {ta:.1f}-{tb:.1f}: T/A^2 = {T/AMP**2:.4e}  max|xi|(R<12) = {rec[m,3][-1]:.3f} kpc  rms(R<8) = {rec[m,4][-1]:.3f}")
print("\n".join(out))
open(f"/home/claude/gkr/dossier_1145/V/out_sim2d_k{kap}_A{AMP}_NR{NR}_NF{NF}_{MODE}.txt", "w").write("\n".join(out) + "\n")
