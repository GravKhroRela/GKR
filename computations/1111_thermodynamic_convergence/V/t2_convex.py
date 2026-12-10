"""
1111 / V -- T2: ground state of the polarized charge (baryons given).
Units: kpc, km/s, Msun.

Energy of the charge at rest (x 4 pi G, per volume), lambda given:
   e(q; lam) = lam*U1(q) + lam(1-lam) q^2/2 - q^2/2 - g_b q - 4 pi G sigma*^2 lam rho
             + (kappa/2) (4 pi G)^2 lam^3 rho^2            (cohesion as contact term, 1096)
With lam = 1:  e = V(q) - g_b q - 4piG s*^2 rho + ...,   V = U1 - q^2/2.
q = G M(<r)/r^2 is LINEAR in rho -> convexity of e in q => convexity in rho.

Checks:
 1. U1' = p + V'  and  V'' >= 0 on [0, a0)            (numerical)
 2. min over shell masses (rho >= 0, sum = M_tot, q <= a0), several random starts,
    lam = 1 with sharp wall at R_w; outside the wall the charge costs +sigma*^2.
    Cases M_tot = 0.5, 1, 1.5 M_law(R_w).
 3. same with a K_u layer (lam ramps to 0 over the outer part): convexity lost
    where (1-lam)^2 > lam V''(q); compare minima from random starts.
"""
import numpy as np
from scipy.optimize import minimize, brentq

G = 4.30091e-6          # kpc (km/s)^2 / Msun
a0 = 1.132e-10 * 3.0857e19 / 1e6   # (km/s)^2/kpc
s2 = 248.0**2
kap = 0.1               # kpc^2


def U1(p):
    s = np.sqrt(np.clip(1 - p / a0, 0, None))
    return p**2 * (4 * (2 + s) / (3 * (1 + s) ** 2) - 0.5)


def Vp(q):
    x = np.clip(q / a0, 0, 1 - 1e-15)
    return 2 * q * ((1 - x) ** -0.5 - 1)


def Vf(q):
    x = np.clip(q / a0, 0, 1)
    return 2 * a0**2 * (4 / 3 - (2 / 3) * np.sqrt(1 - x) * (x + 2) - x**2 / 2)


def check_functions():
    p = np.linspace(1e-6, 0.999, 20001) * a0
    h = 1e-6 * a0
    dU1 = (U1(p + h) - U1(p - h)) / (2 * h)
    err1 = np.max(np.abs(dU1 - (p + Vp(p))) / (p + Vp(p)))
    err2 = np.max(np.abs(U1(p) - p**2 / 2 - Vf(p)) / U1(p))
    V2 = np.gradient(Vp(p), p)
    print(f"[1] max rel |U1' - (p + V')| = {err1:.1e};  max rel |U1 - p^2/2 - V| = {err2:.1e}")
    print(f"    min V'' on (0,a0) = {V2.min():.3e} (>= 0: convex);  U1''min = "
          f"{np.gradient(dU1, p).min():.3f} (article: >= 1)")


def setup(Mb, Rw, n=50, layer=0.0):
    r_edges = np.geomspace(0.5, Rw, n + 1)
    r = np.sqrt(r_edges[1:] * r_edges[:-1])
    vol = 4 / 3 * np.pi * (r_edges[1:] ** 3 - r_edges[:-1] ** 3)
    gb = G * Mb / r**2
    lam = np.ones(n)
    if layer > 0:
        # lambda = sin^2(pi u/2), u linear in ln r over the outer 'layer' (in ln r)
        lnr = np.log(r / Rw)
        u = np.clip(-lnr / layer, 0, 1)
        lam = np.sin(np.pi * u / 2) ** 2
    return r, r_edges, vol, gb, lam


def Vext(q):
    """V extended convexly beyond 0.999 a0 (quadratic), to keep the solver feasible."""
    qc = 0.999 * a0
    out = Vf(np.minimum(q, qc))
    over = np.maximum(q - qc, 0)
    return out + Vp(qc) * over + 0.5 * 1e4 * over**2


def Vpext(q):
    qc = 0.999 * a0
    return np.where(q < qc, Vp(np.minimum(q, qc)), Vp(qc) + 1e4 * (q - qc))


def U1ext(q):
    return q**2 / 2 + Vext(q)


def U1pext(q):
    return q + Vpext(q)


def energy_grad(m, r, vol, gb, lam, Mtot, pen=1e3):
    Mcum = np.concatenate([[0], np.cumsum(m)])
    Mmid = 0.5 * (Mcum[1:] + Mcum[:-1])
    q = G * Mmid / r**2
    rho = m / vol
    e = (lam * U1ext(q) + lam * (1 - lam) * q**2 / 2 - q**2 / 2 - gb * q) / (4 * np.pi * G) \
        - s2 * lam * rho + 0.5 * kap * 4 * np.pi * G * lam**3 * rho**2
    de_dq = (lam * U1pext(q) + lam * (1 - lam) * q - q - gb) / (4 * np.pi * G)
    de_drho = -s2 * lam + kap * 4 * np.pi * G * lam**3 * rho
    E = np.sum(e * vol)
    w = vol * de_dq * G / r**2           # dE/dq_i * dq_i/dM_mid_i
    # dM_mid_i/dm_j = 1 for j < i, 1/2 for j = i
    tail = np.concatenate([np.cumsum(w[::-1])[::-1][1:], [0]])   # sum_{i>j} w_i
    grad = tail + 0.5 * w + de_drho
    over = m.sum() - Mtot
    if over > 0:
        E += pen * s2 * over**2 / Mtot
        grad = grad + 2 * pen * s2 * over / Mtot
    return E, grad


def law_mass(Mb, r):
    gb = G * Mb / r**2
    q = brentq(lambda x: Vp(x) - gb, 1e-12 * a0, a0 * (1 - 1e-12))
    return r**2 * q / G


def solve(Mb, Rw, Mtot, layer=0.0, nstart=5, n=60, seed=0):
    r, re, vol, gb, lam = setup(Mb, Rw, n, layer)
    rng = np.random.default_rng(seed)
    sols = []
    S = s2 * Mtot
    for k in range(nstart):
        m0 = rng.random(n) ** 3
        m0 *= rng.uniform(0.2, 0.99) * Mtot / m0.sum()
        f = lambda x: tuple(v / S if i == 0 else v * Mtot / S for i, v in enumerate(energy_grad(x * Mtot, r, vol, gb, lam, Mtot)))
        res = minimize(f, m0 / Mtot, jac=True, method="L-BFGS-B", bounds=[(0, 1)] * n,
                       options=dict(maxiter=200000, maxfun=400000, ftol=1e-15, gtol=1e-12))
        sols.append((res.fun, res.x * Mtot))
    return r, re, sols


def main():
    check_functions()
    Mb = 6e10; Rw = 300.0
    MlawR = law_mass(Mb, Rw)
    print(f"[2] M_b = {Mb:.1e}, R_w = {Rw} kpc, M_law(R_w) = {MlawR:.3e} Msun")
    for fac in (0.5, 1.0, 1.5):
        Mtot = fac * MlawR
        r, re, sols = solve(Mb, Rw, Mtot, layer=0.0, nstart=4)
        Es = np.array([s[0] for s in sols])
        ms = np.array([s[1] for s in sols])
        spread = np.max(np.abs(ms - ms.mean(0))) / Mtot
        best = ms[np.argmin(Es)]
        Mcum = np.cumsum(best)
        Mlaw = np.array([law_mass(Mb, x) for x in re[1:]])
        inside = Mcum < 0.98 * Mtot
        dev = np.max(np.abs(Mcum[inside & (re[1:] < 0.9 * Rw) & (re[1:] > 5)] / Mlaw[inside & (re[1:] < 0.9 * Rw) & (re[1:] > 5)] - 1)) if np.any(inside & (re[1:] < 0.9*Rw)) else np.nan
        print(f"  M_tot = {fac} M_law: energy spread over starts {Es.max()-Es.min():.2e} (units s*^2 M), "
              f"max mass-profile spread {spread:.1e}; held inside wall {best.sum()/Mtot:.3f}; "
              f"last shell holds {best[-1]/Mtot:.3f}; max |M/M_law-1| in law zone {dev:.3f}")
        if fac == 0.5:
            rex = re[1:][np.argmax(Mcum >= 0.999 * best.sum())]
            rex_law = brentq(lambda x: law_mass(Mb, x) - Mtot, 1, Rw)
            print(f"     exhaustion radius: minimizer {rex:.0f} kpc vs law r_ex {rex_law:.0f} kpc")
    print("[3] K_u layer (outer 0.8 in ln r), M_tot = M_law(R_w):")
    r, re, sols = solve(Mb, Rw, MlawR, layer=0.8, nstart=6, seed=3)
    Es = np.array([s[0] for s in sols]); ms = np.array([s[1] for s in sols])
    print(f"  energies over starts: {np.round(np.sort(Es), 6)}")
    best = ms[np.argmin(Es)]
    _, _, _, gb, lam = setup(Mb, Rw, 60, 0.8)
    Mcum = np.concatenate([[0], np.cumsum(best)]); q = G * 0.5 * (Mcum[1:] + Mcum[:-1]) / r**2
    V2 = np.gradient(Vp(q), q + 1e-30)
    nonconv = (1 - lam) ** 2 > lam * np.maximum(V2, 0)
    print(f"  shells where (1-lam)^2 > lam V''(q) (local non-convexity): {nonconv.sum()} / {len(r)}; "
          f"max q/a0 in layer {np.max(q[lam < 0.99] / a0) if np.any(lam < 0.99) else 0:.3f}; "
          f"mass fraction in layer {best[lam < 0.99].sum()/MlawR:.3f}")
    Mlaw = np.array([law_mass(Mb, x) for x in r])
    for i in range(0, 60, 6):
        print(f"   r={r[i]:7.1f} lam={lam[i]:.3f} q/a0={q[i]/a0:.3f} M/M_law={0.5*(Mcum[i]+Mcum[i+1])/Mlaw[i]:.3f}")
    print(f"   held inside wall: {best.sum()/MlawR:.3f}")


if __name__ == "__main__":
    main()
