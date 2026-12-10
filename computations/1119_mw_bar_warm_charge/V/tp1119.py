#!/usr/bin/env python3
"""1119 V -- copy of the 1115 V test-particle benchmark, with the 1119 warm-charge density
(McMillan 2017 baryons + law, spherical, Q1/Q2) and its total potential (midplane Vc, as in 1115).
Control of the Q3 density scaling.  Original header:
1115 V -- benchmark: torque of an isotropic collisionless halo (LCDM-like) on the
same bar, by test-particle integration (non-linear TW/Weinberg torque, no self-gravity).
Halo density = the GKR spherical-equivalent charge density of model E (same density,
same total potential), or McMillan 2017 NFW. Odd orders cancelled by pi/2-rotated pairs.
Usage: python3 lcdm_testparticle.py <halo: gkr|mcm> <sched: const|slow> <A> <N> """
import sys, pickle, time
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1115/V")
from lib1115 import G, GYR, Phi2, dPhi2

halo = sys.argv[1]; sched = sys.argv[2]; AMP = float(sys.argv[3]); N = int(sys.argv[4])
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
RCR, VCB, OMP = 6.6, 229.0, 35.5
K = AMP * VCB ** 2 / 2
if halo == "E1115":
    # exactly the 1115 V reference construction (model E law density and potential)
    pr = pickle.load(open("/home/claude/gkr/dossier_1115/V/mw_profiles.pkl", "rb"))["E (Rd 2.4, Sthin 33, bulge 1.5e10)"]
    rg = np.concatenate([np.geomspace(1e-3, 0.99, 200), np.linspace(1.0, 12.0, 45)[0:], np.geomspace(12.25, 600, 300)])
    rg = np.unique(rg)
    Vc = np.interp(rg, pr["r"], pr["Vc"])
    Vc = np.where(rg < 1.0, pr["Vc"][0] * (rg / 1.0) ** 0.5, Vc)
    Vc = np.where(rg > 12, pr["Vc"][-1], Vc)
    rho_in = np.interp(rg, pr["r"], pr["rho_sph"])
    slope = np.log(pr["rho_sph"][-1] / pr["rho_sph"][-9]) / np.log(pr["r"][-1] / pr["r"][-9])
    rho = np.where(rg > 12, pr["rho_sph"][-1] * (rg / 12) ** slope, rho_in)
    s_in = np.log(pr["rho_sph"][4] / pr["rho_sph"][0]) / np.log(pr["r"][4] / pr["r"][0])
    rho = np.where(rg < 1.0, pr["rho_sph"][0] * rg ** s_in, rho)
else:
    st = pickle.load(open("q2_store.pkl", "rb"))
    key = {"law": ("McM17", "law"), "lawscaled": ("McM17", "lawscaled"), "nfw": ("McM17", "nfw")}[halo]
    r1, rho1, Vc21 = st[key][0], st[key][1], st[key][2]
    rg = np.unique(np.concatenate([np.geomspace(1e-3, 0.99, 200), r1[(r1 >= 1) & (r1 <= 380)], np.geomspace(381, 600, 60)]))
    Vc = np.sqrt(np.interp(rg, r1, Vc21))
    rho = np.exp(np.interp(np.log(rg), np.log(r1), np.log(rho1)))
gacc = Vc ** 2 / rg
Phi = -np.concatenate([np.cumsum((0.5 * (gacc[1:] + gacc[:-1]) * np.diff(rg))[::-1])[::-1], [0.0]])
Psi = -Phi
rho = rho * np.exp(-(rg / 300.0) ** 2)

# ---- Eddington inversion f(E): validated routine (eddington1119); the 1115 routine had a sign/quadrature
# error (raw f negative on ~53 % of its grid, clamped to 0) -- see check_1115_ref_df.py
import eddington1119 as ED
lp = Psi[::-1]
E_grid = np.linspace(lp[1], lp[-1], 1500)
E2, f2, _ = ED.eddington(rg, rho, Psi, nE=3000)
fE = np.interp(E_grid, E2, f2)
NEGFRAC = float(np.mean(fE < 0))
fE = np.maximum(fE, 0)

rng = np.random.default_rng(seed)
RMAX = 40.0
# sample radii from rho r^2
rs_ = np.linspace(1e-3, RMAX, 20000)
pdf = np.interp(rs_, rg, rho) * rs_ ** 2
cdf = np.cumsum(pdf); cdf /= cdf[-1]
Mhalo = np.trapezoid(4 * np.pi * pdf, rs_)
n = N // 2
r = np.interp(rng.random(n), cdf, rs_)
psi = np.interp(r, rg, Psi)
# speeds: p(v) ~ v^2 f(psi - v^2/2), inverse CDF on a per-particle grid (vectorised in chunks)
v = np.empty(n)
u = np.linspace(0, 1, 400)
for i0 in range(0, n, 20000):
    pp = psi[i0:i0 + 20000, None]
    vv = np.sqrt(2 * pp) * u[None, :]
    w = vv ** 2 * np.interp(pp - vv ** 2 / 2, E_grid, fE)
    c = np.cumsum(w, axis=1); c /= c[:, -1:]
    x = rng.random(len(pp))
    v[i0:i0 + 20000] = [np.interp(x[k], c[k], vv[k]) for k in range(len(pp))]
# directions
def iso(k):
    ct = 2 * rng.random(k) - 1; ph = 2 * np.pi * rng.random(k); st = np.sqrt(1 - ct ** 2)
    return np.stack([st * np.cos(ph), st * np.sin(ph), ct], 1)
X = r[:, None] * iso(n); Vv = v[:, None] * iso(n)
# pairs rotated by pi/2 about z
Rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]])
X = np.vstack([X, X @ Rot.T]); Vv = np.vstack([Vv, Vv @ Rot.T])
mp = Mhalo / len(X)
# check Jeans consistency: <v^2> vs isotropic Jeans at a few radii
def acc(X, t, alpha, amp):
    rr = np.sqrt(np.sum(X ** 2, 1)) + 1e-6
    g = np.interp(rr, rg, gacc)
    a = -(g / rr)[:, None] * X
    if amp > 0:
        ca, sa = np.cos(alpha), np.sin(alpha)
        xp = ca * X[:, 0] + sa * X[:, 1]; yp = -sa * X[:, 0] + ca * X[:, 1]
        P2 = Phi2(rr, K, RCR); dP2 = dPhi2(rr, K, RCR)
        h = P2 / rr ** 2; hp = (dP2 - 2 * P2 / rr) / rr ** 2
        Q = xp ** 2 - yp ** 2
        ax_p = 2 * h * xp; ay_p = -2 * h * yp        # grad of h*(x'^2-y'^2) at fixed r, bar frame
        gx = ca * ax_p - sa * ay_p; gy = sa * ax_p + ca * ay_p
        a[:, 0] -= amp * (hp * Q * X[:, 0] / rr + gx)
        a[:, 1] -= amp * (hp * Q * X[:, 1] / rr + gy)
        a[:, 2] -= amp * (hp * Q * X[:, 2] / rr)
    return a

TEND = 1.5 * GYR; TG = 0.3 * GYR
dt = 0.0004 * GYR
nst = int(TEND / dt)
def Om(t):
    if sched == "const": return OMP
    return OMP + 4.5 * (TEND - t) / GYR       # decelerating at 4.5 km/s/kpc/Gyr, reaches 35.5 at end
def amp(t):
    return 1.0 if t > TG else 0.5 * (1 - np.cos(np.pi * t / TG))
t = 0.0; alpha = 0.0
Lz0 = np.sum(X[:, 0] * Vv[:, 1] - X[:, 1] * Vv[:, 0]) * mp
rec = []
a = acc(X, t, alpha, amp(t))
t0 = time.time()
for s in range(nst):
    Vv += 0.5 * dt * a
    X += dt * Vv
    alpha += Om(t + 0.5 * dt) * dt
    t += dt
    a = acc(X, t, alpha, amp(t))
    Vv += 0.5 * dt * a
    if s % 50 == 0 or s == nst - 1:
        Lz = np.sum(X[:, 0] * Vv[:, 1] - X[:, 1] * Vv[:, 0]) * mp
        rec.append((t / GYR, Om(t), Lz - Lz0))
rec = np.array(rec)
I = 1.24 * 4 * K * RCR ** 3 / (3 * G)
out = [f"[validated DF; negative f clamped on {100*NEGFRAC:.1f} % of E grid] halo={halo} sched={sched} A={AMP} N={len(X)} Mhalo(<{RMAX})={Mhalo:.3e} I_bar={I:.2e} runtime {time.time()-t0:.0f}s"]
# torque in windows
for (ta, tb) in [(0.3, 0.6), (0.6, 0.9), (0.9, 1.2), (1.2, 1.5)]:
    m = (rec[:, 0] >= ta) & (rec[:, 0] <= tb)
    c = np.polyfit(rec[m, 0] * GYR, rec[m, 2], 1)[0]
    out.append(f"  t {ta:.1f}-{tb:.1f} Gyr  Om_p {Om(ta*GYR):.1f}->{Om(tb*GYR):.1f}: torque on halo {c:.2e} Msun(km/s)^2"
               f" -> dOm_p/dt = {-c/I*GYR:.2f} km/s/kpc/Gyr")
print("\n".join(out))
open(f"out_tp1119_{halo}_{sched}_A{AMP}_N{len(X)}_s{seed}.txt", "w").write("\n".join(out) + "\n")
np.save(f"rec_tp1119_{halo}_{sched}_A{AMP}_s{seed}.npy", rec)
