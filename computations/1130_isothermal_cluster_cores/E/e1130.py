"""Dossier 1130 (E): isothermal cluster cores (author's hypothesis). Part A: isothermal Jeans model matched to an
outer NFW (density and mass continuous at r1) with a static BCG; Part B: Bose degeneracy and collision regime.
Units: kpc, km/s, Msun.
"""
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.optimize import brentq, least_squares

G = 4.30091e-6; H = 0.7; Z = 0.25; OM = 0.3
RHO_CRIT = 277.5 * H**2 * (OM * (1 + Z)**3 + 1 - OM)
FB = 0.156
out = []
def say(s=""):
    print(s, flush=True); out.append(s)

def c200(M):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * Z**1.21); b = -0.101 + 0.026 * Z
    return 10**(a + b * np.log10(M * H / 1e12))

def nfw(M200):
    c = c200(M200); R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3); rs = R200 / c
    m = lambda x: np.log(1 + x) - x / (1 + x)
    Mc = lambda r: (1 - FB) * M200 * m(r / rs) / m(c)
    rho = lambda r: (1 - FB) * M200 / (4 * np.pi * rs**3 * m(c)) / ((r / rs) * (1 + r / rs)**2)
    return R200, rs, Mc, rho

def iso_profile(rho0, sig, Mb, rmax=400.0):
    def f(r, y):
        lnrho, M = y
        return [-G * (M + Mb(r)) / (sig**2 * r**2), 4 * np.pi * r**2 * np.exp(lnrho)]
    r0 = 1e-3
    sol = solve_ivp(f, [r0, rmax], [np.log(rho0), 4 / 3 * np.pi * r0**3 * rho0], rtol=1e-8, atol=1e-6,
                    dense_output=True, max_step=1.0)
    return sol

def match(sig, Mb, Mc, rho_nfw):
    """Find rho0 such that at the first density crossing r1 the masses also match."""
    rr = np.logspace(-1, np.log10(400), 1500)
    def mismatch(lrho0):
        sol = iso_profile(10**lrho0, sig, Mb)
        lr, M = sol.sol(rr)
        d = lr - np.log(rho_nfw(rr))
        idx = np.where((d[:-1] < 0) & (d[1:] >= 0) | (d[:-1] > 0) & (d[1:] <= 0))[0]
        if len(idx) == 0:
            return np.nan, np.nan
        i = idx[-1] if d[0] < 0 else idx[0]
        r1 = rr[i]
        return np.log(M[i] / Mc(r1)), r1
    grid = np.linspace(5, 10.5, 111)
    vals = [mismatch(g) for g in grid]
    sols = []
    for k in range(len(grid) - 1):
        a, b = vals[k][0], vals[k + 1][0]
        if np.isfinite(a) and np.isfinite(b) and a * b < 0:
            l = brentq(lambda g: mismatch(g)[0], grid[k], grid[k + 1], xtol=1e-4)
            sols.append((l, mismatch(l)[1]))
    return sols

def sigma_bcg(Ms, Re, Mc):
    a = Re / 1.815
    r = np.logspace(-2, 3.5, 3000)
    rho_s = Ms * a / (2 * np.pi * r * (r + a)**3)
    Mt = Ms * r**2 / (r + a)**2 + Mc(r)
    integ = rho_s * G * Mt / r**2
    tail = np.trapezoid(integ, r) - cumulative_trapezoid(integ, r, initial=0)
    s2 = tail / rho_s
    sel = r <= Re
    return np.sqrt(np.trapezoid(rho_s[sel] * s2[sel] * r[sel]**2, r[sel]) / np.trapezoid(rho_s[sel] * r[sel]**2, r[sel]))

def measures(rho_c, r, R200, rs, Mb):
    fs = (r >= 3) & (r <= 100)
    x, y = r[fs], np.log(rho_c[fs])
    gn = lambda p: p[0] - p[1] * np.log(x / rs) - (3 - p[1]) * np.log(1 + x / rs) - y
    pb = least_squares(gn, [y[0], 1.0], bounds=([-np.inf, 0], [np.inf, 2.5])).x
    cn = lambda p: p[0] - np.log(10**p[1] + x) - 2 * np.log(rs + x) - y
    pc = least_squares(cn, [y[0] + np.log(x[0] * rs**2), 1.0], bounds=([-np.inf, -2], [np.inf, 3])).x
    sel = (r >= 0.003 * R200) & (r <= 0.03 * R200)
    rho_b = np.gradient(Mb(r), r) / (4 * np.pi * r**2)
    gam = -np.polyfit(np.log(r[sel]), np.log(rho_c[sel] + rho_b[sel]), 1)[0]
    return pb[1], pc[1], gam

def verdict(b, lc, g):
    v = lambda d, t: "OUI" if d <= t else ("PARTIEL" if d <= 2 * t else "NON")
    return v(abs(b - 0.5), 0.17), v(abs(lc - 1.14), 0.22), v(abs(g - 1.16), 0.09)

r = np.logspace(-1, np.log10(400), 2000)
say("=== Part A ===")
summ_a = []; summ_b = []
for M200 in (0.4e15, 1e15, 2e15):
    R200, rs, Mc, rho_n = nfw(M200)
    for Ms in (0.7e12, 1.5e12, 3e12):
        for Re in (20.0, 40.0):
            a = Re / 1.815
            Mb = lambda x, Ms=Ms, a=a: Ms * x**2 / (x + a)**2
            sb = sigma_bcg(Ms, Re, Mc)
            best = None
            for sig in list(range(200, 501, 25)) + [round(sb)]:
                sols = match(sig, Mb, Mc, rho_n)
                if not sols:
                    continue
                l, r1 = min(sols)            # lowest central density = largest core
                sol = iso_profile(10**l, sig, Mb)
                lr, _ = sol.sol(r)
                rho_c = np.where(r < r1, np.exp(lr), rho_n(r))
                b, lc, g = measures(rho_c, r, R200, rs, Mb)
                vv = verdict(b, lc, g)
                score = sum({"OUI": 0, "PARTIEL": 1, "NON": 2}[x] for x in vv)
                if sig == round(sb):
                    summ_b.append((b, lc, g, r1))
                    say(f"M200={M200:.1e} M*={Ms:.1e} Re={Re:.0f}: RULE b sigma_BCG={sb:.0f} -> r1={r1:.0f} kpc rho0={10**l:.2e} beta={b:.2f} logrc={lc:.2f} gamma={g:.2f} {vv}")
                elif best is None or score < best[0]:
                    best = (score, sig, r1, l, b, lc, g, vv)
            if best:
                summ_a.append(best)
                say(f"M200={M200:.1e} M*={Ms:.1e} Re={Re:.0f}: RULE a best sigma={best[1]} r1={best[2]:.0f} beta={best[4]:.2f} logrc={best[5]:.2f} gamma={best[6]:.2f} {best[7]}")
B = np.array([s[:3] for s in summ_b])
say(f"Rule b means: beta={B[:,0].mean():.2f} ({B[:,0].min():.2f}-{B[:,0].max():.2f}), log rc={B[:,1].mean():.2f} ({B[:,1].min():.2f}-{B[:,1].max():.2f}), gamma={B[:,2].mean():.2f} ({B[:,2].min():.2f}-{B[:,2].max():.2f}) -> {verdict(*B.mean(axis=0))}")
say(f"Rule a: grid points with all three OUI: {sum(1 for s in summ_a if s[0]==0)}/{len(summ_a)}; best sigmas {sorted(set(s[1] for s in summ_a))}")

say("")
say("=== Part B1: Bose degeneracy D = rho h^3 / ((2 pi)^1.5 m^4 sigma^3) ===")
h = 6.626e-27; eVg = 1.783e-33; msun_kpc3 = 6.77e-32
cases = [("cluster core", 1e8, 400), ("cluster core", 1e7, 400), ("MW corotation", 1e7, 150), ("dwarf centre", 1e7, 30)]
for name, rho, sig in cases:
    rho_g = rho * msun_kpc3; s = sig * 1e5
    m_c = (rho_g * h**3 / (2.612 * (2 * np.pi)**1.5 * s**3))**0.25 / eVg
    Ds = {m: rho_g * h**3 / ((2 * np.pi)**1.5 * (m * eVg)**4 * s**3) for m in (6e-3, 1e-2, 1.8)}
    say(f"{name} rho={rho:.0e} sigma={sig}: no condensation for m > {m_c:.1f} eV; D(6e-3)={Ds[6e-3]:.1e} D(1e-2)={Ds[1e-2]:.1e} D(1.8)={Ds[1.8]:.1e}")

say("")
say("=== Part B2: collision rate (contact, lambda=1; zero at lambda=0) ===")
for m in (6e-3, 1e-2, 1.8):
    sm = 1.48e15 * m**5
    for rho, sig in ((1e8, 400), (1e7, 400)):
        t = 1 / (rho * msun_kpc3 * sm * sig * 1e5) / 3.156e16
        say(f"m={m} eV sigma/m={sm:.2e} cm2/g, rho={rho:.0e}, sigma={sig}: t_coll={t:.2e} Gyr, collisions per 10 Gyr={10/t:.1e}")
open("/home/claude/gkr/dossier_1130/E/out_e1130.txt", "w").write("\n".join(out) + "\n")
