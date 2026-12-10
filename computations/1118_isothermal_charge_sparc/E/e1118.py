"""
Dossier 1118 / E -- is a self-gravitating ISOTHERMAL charge (ordinary gravity, no support)
accepted by SPARC as well as the law?

Models (same Upsilon for all; main run: Upsilon_disk = 0.5, Upsilon_bul = 0.7):
  L  : the law. q solves V'(q) = g_b with V'(p) = 2p[(1-p/a0)^(-1/2) - 1]; g = g_b + q.
  I1 : isothermal charge, rho_c = rho0 exp[-(Phi_b+Phi_c)/sigma^2], sigma^4 = G M_b a0/4 (1 param: rho0).
  I2 : same, sigma free (2 params).
  NFW: reference, 2 params.
Also: ceiling test, max Vflat in SPARC vs sqrt(2) sigma* = 351 km/s.
Units: kpc, km/s, Msun.
"""
import numpy as np, os, sys
from scipy.integrate import odeint
from scipy.optimize import minimize, minimize_scalar, brentq

G = 4.30091e-6                       # kpc (km/s)^2 / Msun
a0 = 1.132e-10 * 3.0857e19 / 1e6     # (km/s)^2/kpc  (= 3493)
SST = 248.0
DATA = "/home/claude/depot_gkr/data/sparc"
OUT = "/home/claude/gkr/dossier_1118/E"
UD, UB = 0.5, 0.7


def read_master():
    rows = {}
    lines = open(f"{DATA}/SPARC_Lelli2016c.mrt").read().splitlines()
    for ln in lines:
        t = ln.split()
        if len(t) < 18:
            continue
        try:
            name = t[0]; T = int(t[1]); D = float(t[2]); inc = float(t[5])
            L36 = float(t[7]); MHI = float(t[13]); Vf = float(t[15]); Q = int(t[17])
        except ValueError:
            continue
        rows[name] = dict(T=T, D=D, inc=inc, L36=L36 * 1e9, MHI=MHI * 1e9, Vflat=Vf, Q=Q)
    return rows


def read_rot(name):
    a = np.loadtxt(f"{DATA}/rotmod/{name}_rotmod.dat", comments="#")
    return dict(r=a[:, 0], v=a[:, 1], e=a[:, 2], vg=a[:, 3], vd=a[:, 4], vb=a[:, 5])


def vbar2(d, ud, ub):
    return d["vg"] * np.abs(d["vg"]) + ud * d["vd"] * np.abs(d["vd"]) + ub * d["vb"] * np.abs(d["vb"])


def baryon_mass(m, d, ud, ub):
    rl = d["r"][-1]
    Lbul = d["vb"][-1] ** 2 * rl / G            # Upsilon=1 bulge "luminosity" (Msun units)
    Ldisk = max(m["L36"] - Lbul, 0.0)
    return ud * Ldisk + ub * Lbul + 1.33 * m["MHI"]


# ---------------- law ----------------
def Vp(p):
    return 2 * p * ((1 - p / a0) ** -0.5 - 1)


def law_q(gb):
    out = np.zeros_like(gb)
    for i, g in enumerate(gb):
        if g <= 0:
            continue
        out[i] = brentq(lambda p: Vp(p) - g, 0.0, a0 * (1 - 1e-15))
    return out


# ---------------- isothermal (Poisson-Boltzmann) ----------------
class Iso:
    def __init__(self, r, vb2):
        self.r = r
        r1, rl = r[0], r[-1]
        vb2c = np.clip(vb2, 0, None)
        self.x = np.linspace(np.log(1e-3 * r1), np.log(1.02 * rl), 500)
        rr = np.exp(self.x)
        v2 = np.interp(rr, r, vb2c)
        v2 = np.where(rr < r1, vb2c[0] * (rr / r1) ** 2, v2)
        gb = v2 / rr
        # Phi_b(r) = int_0^r g_b dr' (zero at centre); below grid start ~ g_b linear -> negligible
        self.phib = np.concatenate([[0], np.cumsum(0.5 * (gb[1:] + gb[:-1]) * np.diff(rr))])
        self.rr = rr

    def vc2(self, rho0, s2):
        rr, phib = self.rr, self.phib

        def rhs(y, x):
            r = np.exp(x)
            M, ph = y
            pb = np.interp(x, self.x, phib)
            return [4 * np.pi * r**3 * rho0 * np.exp(-(pb + ph) / s2), G * M / r]
        r0 = rr[0]
        y0 = [4 / 3 * np.pi * r0**3 * rho0, 0.0]
        sol = odeint(rhs, y0, self.x, rtol=1e-7, atol=[1e-6 * y0[0] + 1e-30, 1e-10])
        M = np.interp(np.log(self.r), self.x, sol[:, 0])
        return G * M / self.r


def nfw_v2(r, lrs, lrhos):
    rs, rhos = 10**lrs, 10**lrhos
    x = r / rs
    M = 4 * np.pi * rhos * rs**3 * (np.log(1 + x) - x / (1 + x))
    return G * M / r


def chi2(v, d, floor=0.0):
    e2 = d["e"] ** 2 + (floor * d["v"]) ** 2
    return np.sum((v - d["v"]) ** 2 / e2)


def fit_galaxy(name, m, d, ud=UD, ub=UB, floor=0.0):
    vb2 = vbar2(d, ud, ub)
    r = d["r"]; N = len(r)
    Mb = baryon_mass(m, d, ud, ub)
    res = dict(name=name, N=N, Mb=Mb, Vflat=m["Vflat"])
    # law
    q = law_q(np.clip(vb2, 0, None) / r)
    vL = np.sqrt(np.clip(vb2 + q * r, 0, None))
    res["chi_L"] = chi2(vL, d, floor); res["vL"] = vL
    iso = Iso(r, vb2)
    # I1
    s2 = np.sqrt(G * Mb * a0 / 4.0)
    res["sig1"] = np.sqrt(s2)
    def c1(lr):
        return chi2(np.sqrt(np.clip(vb2 + iso.vc2(10**lr, s2), 0, None)), d, floor)
    grid = np.linspace(3, 11, 33); cs = [c1(g) for g in grid]; i = int(np.argmin(cs))
    o = minimize_scalar(c1, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, 32)]), method="bounded",
                        options=dict(xatol=1e-3))
    res["chi_I1"], res["lrho1"] = o.fun, o.x
    res["vI1"] = np.sqrt(np.clip(vb2 + iso.vc2(10**o.x, s2), 0, None))
    # I2
    def c2(p):
        return chi2(np.sqrt(np.clip(vb2 + iso.vc2(10**p[0], 10**(2 * p[1])), 0, None)), d, floor)
    best = (np.inf, None)
    ls1 = np.log10(res["sig1"])
    for ls in np.linspace(ls1 - 0.6, ls1 + 0.4, 11):
        for lr in np.linspace(3, 11, 17):
            c = c2((lr, ls))
            if c < best[0]:
                best = (c, (lr, ls))
    o2 = minimize(c2, best[1], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3, maxiter=400))
    res["chi_I2"], res["lrho2"], res["sig2"] = o2.fun, o2.x[0], 10**o2.x[1]
    # NFW
    def cn(p):
        return chi2(np.sqrt(np.clip(vb2 + nfw_v2(r, *p), 0, None)), d, floor)
    best = (np.inf, None)
    for lrs in np.linspace(-0.5, 2.5, 13):
        for lrh in np.linspace(4, 10, 25):
            c = cn((lrs, lrh))
            if c < best[0]:
                best = (c, (lrs, lrh))
    o3 = minimize(cn, best[1], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3))
    res["chi_N"] = o3.fun
    res["rM"] = np.sqrt(G * Mb / a0)
    res["gb"] = np.clip(vb2, 0, None) / r
    return res


def main():
    M = read_master()
    sel = [n for n, m in M.items() if m["Q"] <= 2 and m["inc"] >= 30 and os.path.exists(f"{DATA}/rotmod/{n}_rotmod.dat")]
    print("selected", len(sel))
    # ceiling test
    vf = np.array([M[n]["Vflat"] for n in M if M[n]["Vflat"] > 0])
    nm = [n for n in M if M[n]["Vflat"] > 0]
    top = sorted(zip(vf, nm))[-6:]
    print(f"ceiling: sqrt(2)*sigma* = {np.sqrt(2)*SST:.0f} km/s; max Vflat in SPARC = {vf.max():.0f}; top: {top}")
    floor = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
    rows = []; resid = []
    for k, n in enumerate(sorted(sel)):
        d = read_rot(n)
        if len(d["r"]) < 5:
            continue
        r = fit_galaxy(n, M[n], d, floor=floor)
        rows.append(r)
        for j in range(r["N"]):
            resid.append((r["name"], d["r"][j] / r["rM"], r["gb"][j] / a0, d["v"][j], d["e"][j],
                          r["vL"][j], r["vI1"][j]))
        if k % 20 == 0:
            print(k, n, flush=True)
    import csv
    tag = "" if floor == 0 else f"_floor{int(floor*100)}"
    with open(f"{OUT}/e1118_fits{tag}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "N", "Mb", "Vflat", "sig1", "sig2", "lrho1", "lrho2", "chi_L", "chi_I1", "chi_I2", "chi_N"])
        for r in rows:
            w.writerow([r[k] for k in ["name", "N", "Mb", "Vflat", "sig1", "sig2", "lrho1", "lrho2",
                                         "chi_L", "chi_I1", "chi_I2", "chi_N"]])
    with open(f"{OUT}/e1118_resid{tag}.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["name", "r_rM", "gb_a0", "vobs", "err", "vL", "vI1"])
        w.writerows(resid)
    print("done", len(rows))


if __name__ == "__main__":
    main()
