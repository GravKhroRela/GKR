"""Dossier 1139 (E): semi-analytic satellite orbits in the frozen cluster core with Chandrasekhar friction x F,
monotonic Jacobi truncation, satellites = Hernquist stars + the law's charge (M_ch = r^2 q/G).
Measures f_dep: fraction of the accreted stellar mass deposited within 20 kpc. Units kpc, km/s, Msun."""
import numpy as np
from scipy.special import erf
from scipy.integrate import cumulative_trapezoid

G = 4.30091e-6; A0 = 3493.0; H = 0.7; Z = 0.25; OM = 0.3; FB = 0.156
RHO_CRIT = 277.5 * H**2 * (OM * (1 + Z)**3 + 1 - OM)
M200, MS, FEX = 1e15, 1.5e12, 0.7
def c200(M):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * Z**1.21); b = -0.101 + 0.026 * Z
    return 10**(a + b * np.log10(M * H / 1e12))
c = c200(M200); R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3); rs = R200 / c
mf = lambda x: np.log(1 + x) - x / (1 + x)
rho_s = (1 - FB) * M200 / (4 * np.pi * rs**3 * mf(c))
re_of = lambda m: 10**(0.56 * np.log10(m) - 5.54)
Mseed = (1 - FEX) * MS; aseed = re_of(Mseed) / 1.815
Mh = lambda r: 4 * np.pi * rho_s * rs**3 * mf(r / rs) + Mseed * r**2 / (r + aseed)**2
rho_h = lambda r: rho_s / ((r / rs) * (1 + r / rs)**2) + Mseed * aseed / (2 * np.pi * r * (r + aseed)**3)
# isotropic Jeans dispersion of the host (charge + seed) in the total potential
rg = np.logspace(-2, 4, 3000)
integ = rho_h(rg) * G * Mh(rg) / rg**2
tail = np.trapezoid(integ, rg) - cumulative_trapezoid(integ, rg, initial=0)
sig_tab = np.sqrt(tail / rho_h(rg))
sig = lambda r: np.interp(r, rg, sig_tab)
dlnM = lambda r: (np.log(Mh(r * 1.02)) - np.log(Mh(r / 1.02))) / (2 * np.log(1.02))

def law_q(gb):
    lo = np.zeros_like(gb); hi = np.full_like(gb, A0 * (1 - 1e-13))
    for _ in range(80):
        mid = 0.5 * (lo + hi); fv = 2 * mid * ((1 - mid / A0)**-0.5 - 1) - gb
        lo = np.where(fv < 0, mid, lo); hi = np.where(fv < 0, hi, mid)
    return 0.5 * (lo + hi)
rr = np.logspace(-2, 3, 300)

def run(F, seed, T=6.0, dt_myr=0.5):
    rng = np.random.default_rng(seed)
    ms = np.array([2e11] * 3 + [7.5e10] * 4 + [2.5e10] * 6); ms *= FEX * MS / ms.sum()
    n = len(ms); a = re_of(ms) / 1.815
    Mch = np.array([rr**2 * law_q(G * m * rr**2 / (rr + aa)**2 / rr**2) / G for m, aa in zip(ms, a)])
    def Msat(j, r):
        return ms[j] * r**2 / (r + a[j])**2 + np.interp(r, rr, Mch[j])
    def Mstar(j, r):
        return ms[j] * r**2 / (r + a[j])**2
    R0 = rng.uniform(80, 200, n)
    ct = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * np.pi, n); st = np.sqrt(1 - ct**2)
    nhat = np.stack([st * np.cos(ph), st * np.sin(ph), ct], 1)
    rnd = rng.normal(size=(n, 3)); t = np.cross(nhat, rnd); t /= np.linalg.norm(t, axis=1)[:, None]
    x = R0[:, None] * nhat; vc = np.sqrt(G * Mh(R0) / R0); v = 0.5 * vc[:, None] * t
    rt = np.full(n, 1e3); alive = np.ones(n, bool); dep = 0.0
    def jacobi(j, R):
        den = max((2 - dlnM(R)) * Mh(R), 0.1 * Mh(R)); r = rt[j]
        for _ in range(30):
            rn = R * (Msat(j, r) / den)**(1 / 3); r = 0.5 * (r + rn)
        return r
    for j in range(n):
        rt[j] = jacobi(j, R0[j])          # initial truncation, not deposited (outside 20 kpc)
    def acc(x, v):
        R = np.linalg.norm(x, axis=1); V = np.linalg.norm(v, axis=1) + 1e-9
        ag = -G * Mh(R)[:, None] * x / R[:, None]**3
        Mb = np.array([Msat(j, rt[j]) for j in range(n)])
        X = V / (np.sqrt(2) * sig(R))
        bmin = np.maximum(G * Mb / V**2, 1.4 * a)
        lnL = 0.5 * np.log(1 + (R / bmin)**2)
        fac = erf(X) - 2 * X / np.sqrt(np.pi) * np.exp(-X**2)
        adf = -F * 4 * np.pi * G**2 * Mb * rho_h(R) * lnL * fac / V**3
        return ag + adf[:, None] * v
    dt = dt_myr * 1e-3 / 0.9778; nst = int(T / 0.9778 / dt)
    A = acc(x, v)
    for s in range(nst):
        v[alive] += 0.5 * dt * A[alive]; x[alive] += dt * v[alive]
        R = np.linalg.norm(x, axis=1)
        if s % 4 == 0:
            for j in np.where(alive)[0]:
                rn = jacobi(j, R[j])
                if rn < rt[j]:
                    ds = Mstar(j, rt[j]) - Mstar(j, rn)
                    if R[j] < 20: dep += ds
                    rt[j] = rn
        for j in np.where(alive & (R < 1.5))[0]:
            dep += Mstar(j, rt[j]); alive[j] = False
        A = acc(x, v); v[alive] += 0.5 * dt * A[alive]
    R = np.linalg.norm(x, axis=1)
    for j in np.where(alive & (R < 20))[0]:
        dep += Mstar(j, rt[j])
    return dep / ms.sum(), int((~alive).sum())

out = []
for F in (1.0, 1.5, 2.0, 3.0):
    res = [run(F, s) for s in range(20)]
    fd = np.array([r[0] for r in res]); mg = np.array([r[1] for r in res])
    line = f"F={F}: f_dep mean={fd.mean():.3f} median={np.median(fd):.3f} 16-84%=[{np.percentile(fd,16):.3f},{np.percentile(fd,84):.3f}] merged/13 mean={mg.mean():.1f}"
    print(line, flush=True); out.append(line)
# core-stalling cross-check: radius where enclosed charge equals deposited stellar mass
Mc = lambda r: 4 * np.pi * rho_s * rs**3 * mf(r / rs)
for fd in (0.15, 0.3, 0.5, 0.8):
    Md = fd * FEX * MS; rc = np.interp(Md, Mc(rg), rg)
    line = f"core stalling: f_dep={fd}: Mdep={Md:.2e} -> r_core ~ {rc:.1f} kpc"; print(line); out.append(line)
open("/home/claude/gkr/dossier_1139/E/out_e1139.txt", "w").write("\n".join(out) + "\n")
