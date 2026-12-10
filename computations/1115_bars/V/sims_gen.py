#!/usr/bin/env python3
"""1115 V -- generic versions of the two torque experiments for any profile in a pickle:
  mode 'tp'  : isotropic collisionless halo of density rho_sph (LCDM-like, Eddington DF),
               test particles in the same total potential, torque = d L_z/dt;
  mode 'osc' : GKR charge as cold anisotropic oscillators (round part rho_round with
               omega^2 = 4piG rho {V'', V'/q} ; in-plane layer with s 2piG Sigma_L k, k = 2/R),
               torque = bar work rate / Omega_p (Jacobi), optional damping GAM.
Bar: Chiba-Schoenrich profile, strength A at R_CR, R_CR = 1.2 R_bar; pattern decelerating
at eta = -dOm/dt/Om^2 = 0.0035 (sweep), ending at Om_p = V_c(R_CR)/R_CR.
Usage: sims_gen.py <pkl> <key> <tp|osc> <N> [A=0.02] [GAM=0] [seed=1]"""
import sys, pickle, time
import numpy as np
from lib1115 import G, GYR, Phi2, dPhi2, Vp, Vpp

pkl, key, mode, N = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
AMP = float(sys.argv[5]) if len(sys.argv) > 5 else 0.02
GAM = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
seed = int(sys.argv[7]) if len(sys.argv) > 7 else 1
pr = pickle.load(open(pkl, "rb"))[key]
rr = pr["r"]
RCR = pr.get("RCR", 6.6)
VCR = np.interp(RCR, rr, pr["Vc"]); OMP = VCR / RCR
K = AMP * VCR ** 2 / 2
I = 1.24 * 4 * K * RCR ** 3 / (3 * G)
ETA = 0.0035
TEND = 1.5 * GYR; TG = 0.3 * GYR
def Om(t):
    return 1.0 / (1.0 / OMP - ETA * (TEND - t))
amp = lambda t: 1.0 if t > TG else 0.5 * (1 - np.cos(np.pi * t / TG))
rng = np.random.default_rng(seed)
Rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]])

def bar(X, alpha, a_):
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
    return a_ * a

def iso(k):
    ct = 2 * rng.random(k) - 1; ph = 2 * np.pi * rng.random(k); st = np.sqrt(1 - ct ** 2)
    return np.stack([st * np.cos(ph), st * np.sin(ph), ct], 1)

t0 = time.time()
if mode == "tp":
    rmax_prof = rr[-1]
    rg = np.unique(np.concatenate([np.geomspace(1e-3, rr[0], 100), rr, np.geomspace(rmax_prof * 1.01, 600, 300)]))
    Vc = np.interp(rg, rr, pr["Vc"])
    Vc = np.where(rg < rr[0], pr["Vc"][0] * np.sqrt(rg / rr[0]), Vc)
    Vc = np.where(rg > rmax_prof, pr["Vc"][-1], Vc)
    gacc = Vc ** 2 / rg
    Psi = np.concatenate([np.cumsum((0.5 * (gacc[1:] + gacc[:-1]) * np.diff(rg))[::-1])[::-1], [0.0]])
    rs_ = pr["rho_sph"]
    sl_out = np.log(rs_[-1] / rs_[-9]) / np.log(rr[-1] / rr[-9])
    sl_in = np.log(rs_[4] / rs_[0]) / np.log(rr[4] / rr[0])
    rho = np.interp(rg, rr, rs_)
    rho = np.where(rg > rmax_prof, rs_[-1] * (rg / rmax_prof) ** sl_out, rho)
    rho = np.where(rg < rr[0], rs_[0] * (rg / rr[0]) ** sl_in, rho)
    rho *= np.exp(-(rg / 300.0) ** 2)
    lp = Psi[::-1]; lr = rho[::-1]; drdp = np.gradient(lr, lp)
    E_grid = np.linspace(lp[1], lp[-1], 1500)
    def edd(E):
        m = lp < E
        if m.sum() < 2: return 0.0
        s = np.sqrt(np.maximum(E - lp[m], 0))
        return np.trapezoid(drdp[m][::-1], -2 * s[::-1])
    Fq = np.array([edd(E) for E in E_grid])
    fE = np.maximum(np.gradient(Fq, E_grid) / (np.sqrt(8) * np.pi ** 2), 0)
    RMAX = min(40.0, 6 * RCR)
    rs = np.linspace(1e-3, RMAX, 20000); pdf = np.interp(rs, rg, rho) * rs ** 2
    cdf = np.cumsum(pdf); cdf /= cdf[-1]; M = np.trapezoid(4 * np.pi * pdf, rs)
    n = N // 2
    r0 = np.interp(rng.random(n), cdf, rs); psi = np.interp(r0, rg, Psi)
    v = np.empty(n); u = np.linspace(0, 1, 400)
    for i0 in range(0, n, 20000):
        pp = psi[i0:i0 + 20000, None]; vv = np.sqrt(2 * pp) * u[None, :]
        w = vv ** 2 * np.interp(pp - vv ** 2 / 2, E_grid, fE)
        c = np.cumsum(w, 1); c /= c[:, -1:]
        x = rng.random(len(pp))
        v[i0:i0 + 20000] = [np.interp(x[k], c[k], vv[k]) for k in range(len(pp))]
    X = r0[:, None] * iso(n); V = v[:, None] * iso(n)
    X = np.vstack([X, X @ Rot.T]); V = np.vstack([V, V @ Rot.T]); mp = M / len(X)
    def acc(X, V, alpha, a_):
        r = np.linalg.norm(X, axis=1) + 1e-6
        return -(np.interp(r, rg, gacc) / r)[:, None] * X + bar(X, alpha, a_), None
    diag = lambda X, V, Wk: mp * np.sum(X[:, 0] * V[:, 1] - X[:, 1] * V[:, 0])
else:
    q = pr["q"]
    rho_r = pr["rho_round"]; SL = np.maximum(pr["Sigma_layer"], 0)
    w1 = np.concatenate([4 * np.pi * G * rho_r * Vpp(q), 2 * np.pi * G * SL * (2 / rr) * Vpp(q)])
    w2 = np.concatenate([4 * np.pi * G * rho_r * Vp(q) / q, 2 * np.pi * G * SL * (2 / rr) * Vp(q) / q])
    rlo, rhi = max(rr[0], 0.15 * RCR), min(rr[-1], 2.2 * RCR)
    rs = np.linspace(rlo, rhi, 4000)
    pdf3 = np.interp(rs, rr, rho_r) * rs ** 2 * 4 * np.pi
    pdf2 = np.interp(rs, rr, SL) * rs * 2 * np.pi
    M3, M2 = np.trapezoid(pdf3, rs), np.trapezoid(pdf2, rs)
    n3 = int(N / 2 * 0.5); n2 = N // 2 - n3
    c3 = np.cumsum(pdf3); c3 /= c3[-1]; c2 = np.cumsum(pdf2); c2 /= c2[-1]
    r3 = np.interp(rng.random(n3), c3, rs); r2 = np.interp(rng.random(n2), c2, rs)
    d3 = iso(n3); d2 = iso(n2); d2[:, 2] = 0; d2 /= np.linalg.norm(d2, axis=1)[:, None]
    X0 = np.vstack([r3[:, None] * d3, r2[:, None] * d2])
    mpart = np.concatenate([np.full(n3, M3 / n3), np.full(n2, M2 / n2)]) / 2
    W1 = np.concatenate([np.interp(r3, rr, w1[:len(rr)]), np.interp(r2, rr, w1[len(rr):])])
    W2 = np.concatenate([np.interp(r3, rr, w2[:len(rr)]), np.interp(r2, rr, w2[len(rr):])])
    comp = np.concatenate([np.zeros(n3), np.ones(n2)])
    X0 = np.vstack([X0, X0 @ Rot.T]); mpart = np.concatenate([mpart, mpart])
    W1 = np.concatenate([W1, W1]); W2 = np.concatenate([W2, W2]); comp = np.concatenate([comp, comp])
    n0 = X0 / np.linalg.norm(X0, axis=1)[:, None]
    X = X0.copy(); V = np.zeros_like(X); M = M3 + M2
    def acc(X, V, alpha, a_):
        xi = X - X0; xr = np.sum(xi * n0, 1); fb = bar(X, alpha, a_)
        a = fb - W1[:, None] * xr[:, None] * n0 - W2[:, None] * (xi - xr[:, None] * n0)
        if GAM > 0: a -= GAM * V
        return a, fb
    diag = lambda X, V, Wk: Wk
dt = min(0.0003, 0.02 / OMP) * GYR
nst = int(TEND / dt)
t = 0.0; alpha = 0.0; a, fb = acc(X, V, alpha, 0.0); rec = []
Wk = np.zeros(2)
for s in range(nst):
    if mode == "osc":
        pw = mpart * np.sum(fb * V, 1); Wk += 0.5 * dt * np.array([pw[comp == 0].sum(), pw[comp == 1].sum()])
    V += 0.5 * dt * a; X += dt * V; alpha += Om(t + 0.5 * dt) * dt; t += dt
    a, fb = acc(X, V, alpha, amp(t)); V += 0.5 * dt * a
    if mode == "osc":
        pw = mpart * np.sum(fb * V, 1); Wk += 0.5 * dt * np.array([pw[comp == 0].sum(), pw[comp == 1].sum()])
    if s % 50 == 0 or s == nst - 1:
        d = diag(X, V, Wk)
        rec.append([t / GYR, Om(t)] + (list(d) if mode == "osc" else [d, 0.0]))
rec = np.array(rec)
out = [f"{mode} {key} N={len(X)} A={AMP} GAM={GAM} seed={seed}: R_CR={RCR:.2f} V={VCR:.1f} Om_end={OMP:.2f} I_bar={I:.2e} M={M:.2e} ({time.time()-t0:.0f}s)"]
res = []
for (ta, tb) in [(0.5, 1.0), (1.0, 1.5), (0.5, 1.5)]:
    m = (rec[:, 0] >= ta) & (rec[:, 0] <= tb)
    om = np.mean(rec[m, 1])
    if mode == "osc":
        c1 = np.polyfit(rec[m, 0] * GYR, rec[m, 2], 1)[0] / om; c2 = np.polyfit(rec[m, 0] * GYR, rec[m, 3], 1)[0] / om
        T = c1 + c2; extra = f" (round {c1:.2e}, layer {c2:.2e})"
    else:
        T = np.polyfit(rec[m, 0] * GYR, rec[m, 2], 1)[0]; extra = ""
    eta = T / I / om ** 2
    res.append((ta, tb, T, eta))
    out.append(f"  t {ta}-{tb} Gyr, Om {Om(ta*GYR):.1f}->{Om(tb*GYR):.1f}: T = {T:.2e}{extra}  eta = T/(I Om^2) = {eta:.4f}"
               f"  dOm/dt = {-T/I*GYR:.2f} km/s/kpc/Gyr")
print("\n".join(out))
tag = key.replace(" ", "").replace("(", "").replace(")", "").replace(",", "")[:20]
open(f"out_gen_{mode}_{tag}_A{AMP}_g{GAM}_s{seed}.txt", "w").write("\n".join(out) + "\n")
