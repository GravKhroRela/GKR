#!/usr/bin/env python3
"""1119 V -- Q2: isotropic Jeans dispersion of a spherical warm charge carrying the Q1 density,
feeling the full gravity (eta = 0, no support).  sigma^2(r) = rho^-1 int_r^inf rho g dr'.
g: (A) protocol, g = Vtot^2/r in the plane; (B) monopole g = G[Mb_sph(<r) + Mc(<r)]/r^2.
Also: Eddington f(E) >= 0 check, anisotropic variants, isothermal (sigma = const) tests."""
import pickle
import numpy as np
from scipy.integrate import solve_ivp
import mw1119 as M

L = []
def P(s=""):
    print(s); L.append(s)
D = pickle.load(open("q1_profiles.pkl", "rb"))
prof = D["prof"]
RES = [0.1, 0.5, 1.1, 1.6, 2.0, 3.0, 4.3, 5.1, 6.6, 8.2, 11.0, 20, 50, 100, 200]

def jeans(r, rho, g, beta=0.0):
    """sigma_r^2 with constant anisotropy beta: d(rho s^2 r^{2beta})/dr = -rho g r^{2beta}.
    Tail beyond r[-1]: rho ~ r^-2, g ~ V^2/r -> int = rho V^2 r^{2b} /(2-2b) ."""
    w = rho * g * r ** (2 * beta)
    cum = np.concatenate([np.cumsum((0.5 * (w[1:] + w[:-1]) * np.diff(r))[::-1])[::-1], [0.0]])
    tail = rho[-1] * g[-1] * r[-1] * r[-1] ** (2 * beta) / (2 - 2 * beta)
    return (cum + tail) / (rho * r ** (2 * beta))

def build(lab, kind="law"):
    pr = prof[lab]; r = pr["r"]
    if kind in ("law", "lawscaled"):
        rho = pr["rho_law"].copy(); Vc2 = pr["Vlaw2"].copy(); Mc = pr["Mc_law"].copy()
        # residual quadrature jitter of the Bessel sums far out: smooth log rho beyond 12 kpc (cubic in log r)
        m = (r > 10) & (r < 380)
        c = np.polyfit(np.log(r[m]), np.log(rho[m]), 3)
        w = 0.5 * (1 + np.tanh((r - 14) / 1.0))
        rho = np.exp((1 - w) * np.log(np.abs(rho)) + w * np.polyval(c, np.log(r)))
        if kind == "lawscaled":
            # charge part scaled by a constant so that Vc(8.122) = 229.0 (Eilers et al. 2019)
            Vb2 = pr["Vb2"]; i8 = np.argmin(abs(r - 8.122))
            sc = (229.0 ** 2 - Vb2[i8]) / (Vc2[i8] - Vb2[i8])
            rho = rho * sc; Mc = Mc * sc; Vc2 = Vb2 + (Vc2 - Vb2) * sc
    elif kind == "eilers":
        # law curve multiplied by a smooth factor matching Eilers on 5-25 kpc, tapered to 1 outside
        # charge part of the law curve rescaled to match Eilers on 5-25 kpc; constant scale inside 5 kpc
        # (no data there), tapered back to the law beyond 25 kpc
        Vb2 = pr["Vb2"]; Cl = pr["Vlaw2"] - Vb2; fac = np.ones_like(r)
        m = (r >= 5) & (r <= 25)
        fac[m] = (M.V_eilers(r[m]) ** 2 - Vb2[m]) / Cl[m]
        lo = r < 5; fac[lo] = fac[m][0]
        hi = r > 25; fac[hi] = 1 + (fac[m][-1] - 1) * np.exp(-((r[hi] - 25) / 10) ** 2)
        Vc2 = Vb2 + Cl * fac
        rho, Mc = M.rho_from_Vc(r, Vc2, pr["Vb2"])
    elif kind == "nfw":
        rho = M.rho_nfw(r); Vc2 = pr["Vnfw2"]; Mc = r * M.V2_nfw(r) / M.G
    Mb = np.interp(r, pr["rs"], pr["Mb_sph"]); Mb[r < pr["rs"][0]] = pr["Mb_sph"][0] * (r[r < pr["rs"][0]] / pr["rs"][0]) ** 1.2
    gA = Vc2 / r
    gB = M.G * (Mb + Mc) / r ** 2
    return r, rho, Vc2, Mc, gA, gB

P("Q2 -- isotropic Jeans dispersion of the warm charge, sigma (km/s) and sigma/Vc")
store = {}
for lab, kind in [("McM17", "law"), ("McM17", "lawscaled"), ("McM17", "eilers"), ("disc-20%", "law"), ("disc+20%", "law"), ("McM17", "nfw")]:
    r, rho, Vc2, Mc, gA, gB = build(lab, kind)
    if np.any(rho <= 0):
        P(f"  !! {lab}/{kind}: rho_c <= 0 at r = {r[rho<=0][:5]}")
    sA = np.sqrt(jeans(r, rho, gA)); sB = np.sqrt(jeans(r, rho, gB))
    store[(lab, kind)] = (r, rho, Vc2, sA, sB, gA, gB, Mc)
    P(f"== baryons {lab}, Vc from {kind}:   (A) g = Vc^2/r   (B) monopole g")
    P("     r     Vc   sigA  sigA/Vc  sigB  sigB/Vc  dln rho/dln r")
    slope = np.gradient(np.log(rho), np.log(r))
    for R in RES:
        V = np.sqrt(np.interp(R, r, Vc2))
        a = np.interp(R, r, sA); b = np.interp(R, r, sB)
        P(f"  {R:6.2f} {V:6.1f} {a:6.1f}  {a/V:5.3f}  {b:6.1f}  {b/V:5.3f}   {np.interp(R, r, slope):+.2f}")
    m = (r > 0.05) & (r < 100)
    P(f"  sigma_B range on 0.05-100 kpc: {sB[m].min():.0f} - {sB[m].max():.0f} km/s (max at r = {r[m][np.argmax(sB[m])]:.1f} kpc);"
      f" sigma_B(0.1)/sigma_B(6.6) = {np.interp(0.1, r, sB)/np.interp(6.6, r, sB):.2f}, sigma_B(100)/sigma_B(6.6) = {np.interp(100, r, sB)/np.interp(6.6, r, sB):.2f}")

# ------------------------------------------------ anisotropy
P()
P("Anisotropy (McM17 law, monopole g): sigma_r at 6.6 kpc and 1.1 kpc for constant beta")
r, rho, Vc2, sA, sB, gA, gB, Mc = store[("McM17", "law")]
for beta in [-0.5, 0.0, 0.25, 0.5]:
    s = np.sqrt(jeans(r, rho, gB, beta))
    P(f"  beta={beta:+.2f}: sigma_r(1.1)={np.interp(1.1, r, s):6.1f}, sigma_r(6.6)={np.interp(6.6, r, s):6.1f}, sigma_r(50)={np.interp(50, r, s):6.1f}, "
      f"sigma_t(6.6)={np.interp(6.6, r, s)*np.sqrt(1-beta):6.1f}")
P("  (central cusp gamma = 1: an ergodic/anisotropic DF needs beta(0) <= gamma/2 = 0.5)")

# ------------------------------------------------ Eddington positivity
P()
P("Eddington inversion f(E) for the required density in the monopole potential (ergodic DF)")
import eddington1119 as ED
def eddington(r, rho, g, rt=300.0):
    """ergodic DF of the required density, tapered as exp(-(r/rt)^2) far out; Kepler tail for Psi."""
    rr = np.concatenate([r, np.geomspace(r[-1] * 1.01, 2e4, 400)])
    gg = np.concatenate([g, g[-1] * (r[-1] / rr[len(r):]) ** 2])
    rh = np.concatenate([rho, rho[-1] * (r[-1] / rr[len(r):]) ** 2]) * np.exp(-(rr / rt) ** 2)
    Psi = ED.psi_of(rr, gg, tail=gg[-1] * rr[-1])
    return ED.eddington(rr, rh, Psi)
# validation on a case with a known positive DF: NFW alone in its own potential (and Hernquist)
P("  [validation of eddington1119: NFW in own potential -> 0 negative values; Hernquist analytic DF to 1.6e-4]")
for key in [("McM17", "nfw"), ("McM17", "law"), ("McM17", "lawscaled"), ("McM17", "eilers"), ("disc+20%", "law"), ("disc-20%", "law")]:
    r, rho, Vc2, sA, sB, gA, gB, Mc = store[key]
    P(f"  {key}:")
    for rt in (200.0, 500.0, 1000.0):
        E, f, rE = eddington(r, rho, gB, rt)
        m = (rE > 0.02) & (rE < 100); neg = m & (f < 0)
        P(f"    rt={rt:5.0f}: negative at {neg.sum()} of {m.sum()}" + (f" (r(E) = {rE[neg].min():.2f}-{rE[neg].max():.2f} kpc)" if neg.any() else "")
          + "; f at r(E)=0.1,1,6.6,30 kpc: " + ", ".join(f"{np.interp(x, rE[::-1], f[::-1]):.3g}" for x in (0.1, 1, 6.6, 30)))
    E, f, rE = eddington(r, rho, gB)
    m = (rE > 0.02) & (rE < 100)
    neg = m & (f < 0)
    P(f"  {key}: f(E) min/max on 0.02<r(E)<100 kpc = {f[m].min():.3e}/{f[m].max():.3e}; negative at {neg.sum()} of {m.sum()} energies"
      + (f" (r(E) = {rE[neg].min():.2f}-{rE[neg].max():.2f} kpc)" if neg.any() else ""))
    # also with protocol g (A)
    E, f, rE = eddington(r, rho, gA)
    m = (rE > 0.02) & (rE < 100); neg = m & (f < 0)
    P(f"      with g = Vc^2/r : negative at {neg.sum()} energies" + (f" (r(E) = {rE[neg].min():.2f}-{rE[neg].max():.2f})" if neg.any() else ""))

# ------------------------------------------------ isothermal tests
P()
P("Isothermal charge (sigma = const), McM17 baryons, monopole gravity:")
r, rho, Vc2, sA, sB, gA, gB, Mc = store[("McM17", "law")]
Psi = np.concatenate([np.cumsum((0.5 * (gB[1:] + gB[:-1]) * np.diff(r))[::-1])[::-1], [0.0]])
i66 = np.argmin(abs(r - 6.6))
s66 = sB[i66]
P(f"  (i) test density in the REQUIRED total potential, sigma = sigma_Jeans(6.6) = {s66:.0f}, normalised at 6.6 kpc:")
for s in [s66, 0.8 * s66, 1.2 * s66]:
    riso = rho[i66] * np.exp((Psi - Psi[i66]) / s ** 2)
    P(f"     sigma={s:5.0f}: rho_iso/rho_req at r = " + ", ".join(f"{R}:{np.interp(R, r, riso/rho):.2g}" for R in [0.1, 0.5, 1.1, 2, 4.3, 10, 20, 50, 100]))
P("  (ii) self-consistent Poisson-Boltzmann (baryons monopole + own gravity), 2-parameter fit (rho0, sigma) to the")
P("       plane rotation curve of the law on 0.5-25 kpc (and on 5-25 kpc only); V_c in the plane = sqrt(Vbar^2 + G Mc/r)")
pr = prof["McM17"]
Mb_of = lambda x: np.interp(x, pr["rs"], pr["Mb_sph"]) if x >= pr["rs"][0] else pr["Mb_sph"][0] * (x / pr["rs"][0]) ** 1.2
rr_eval = r[(r > 0.02) & (r < 60)]
def pb(lrho0, s):
    rho0 = 10 ** lrho0 * M.PC3
    def f(x, y):
        Mc_, lnr = y
        g = M.G * (Mb_of(x) + Mc_) / x ** 2
        return [4 * np.pi * x ** 2 * np.exp(lnr), -g / s ** 2]
    x0 = 1e-3
    sol = solve_ivp(f, [x0, rr_eval[-1]], [4 / 3 * np.pi * x0 ** 3 * rho0, np.log(rho0)], t_eval=rr_eval, rtol=1e-8, atol=1e-3,
                    method="LSODA")
    if not sol.success or len(sol.t) < len(rr_eval):
        return None
    return sol.y[0], np.exp(sol.y[1])
from scipy.optimize import minimize
Vlaw = np.sqrt(np.interp(rr_eval, r, Vc2)); Vb2e = np.interp(rr_eval, r, pr["Vb2"])
rhoreq = np.interp(rr_eval, r, rho)
for lo, hi in [(0.5, 25), (5, 25)]:
    m = (rr_eval >= lo) & (rr_eval <= hi)
    def cost(p):
        o = pb(*p)
        if o is None: return 1e3
        V = np.sqrt(Vb2e + M.G * o[0] / rr_eval)
        return np.mean(np.log(V[m] / Vlaw[m]) ** 2)
    best = None
    for l0 in [-1.5, -1, -0.5, 0, 0.5, 1.0]:
        for s in [120, 150, 180]:
            o = minimize(cost, [l0, s], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-10, maxiter=400))
            if best is None or o.fun < best.fun: best = o
    o = pb(*best.x)
    V = np.sqrt(Vb2e + M.G * o[0] / rr_eval)
    dv = V / Vlaw - 1
    P(f"   fit {lo}-{hi} kpc: rho0={10**best.x[0]:.3g} Msun/pc^3, sigma={best.x[1]:.1f} km/s, rms dV/V on fit range = {np.sqrt(best.fun)*100:.1f} %")
    P("     r:      " + "  ".join(f"{R:6.2f}" for R in [0.1, 0.5, 1.1, 2, 3, 4.3, 6.6, 10, 15, 25, 50]))
    P("     dV/V %: " + "  ".join(f"{100*np.interp(R, rr_eval, dv):+6.1f}" for R in [0.1, 0.5, 1.1, 2, 3, 4.3, 6.6, 10, 15, 25, 50]))
    P("     rho/req:" + "  ".join(f"{np.interp(R, rr_eval, o[1]/rhoreq):6.2f}" for R in [0.1, 0.5, 1.1, 2, 3, 4.3, 6.6, 10, 15, 25, 50]))
pickle.dump(store, open("q2_store.pkl", "wb"))
open("out_q2_jeans.txt", "w").write("\n".join(L) + "\n")
