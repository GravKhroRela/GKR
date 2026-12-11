"""Dossier 1126 (E): Coma ultra-diffuse galaxies as members of a non-polarisable cluster (v26).

Units: kpc, km/s, Msun.
"""
import csv
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import cumulative_trapezoid, trapezoid

G = 4.30091e-6; A0 = 3493.0; SIG = 248.0; KU = 6.1e12; H = 0.7
RHO_CRIT = 277.5 * H**2; RHO_C_MEAN = 0.26 * RHO_CRIT; FB = 0.156
PEN = 12.6 * RHO_C_MEAN * SIG**2
out = []
def say(s=""):
    print(s); out.append(s)

def U1(p):
    p = np.asarray(p, float); s = np.sqrt(np.clip(1 - p / A0, 0, 1))
    return np.where(p >= A0, np.inf, p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5))

def q_law(gb):
    """Vectorised solution of V'(q) = gb by bisection."""
    gb = np.asarray(gb, float)
    lo = np.zeros_like(gb); hi = np.full_like(gb, A0 * (1 - 1e-12))
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        f = 2 * mid * ((1 - mid / A0)**-0.5 - 1) - gb
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return 0.5 * (lo + hi)

class NFW:
    def __init__(self, M200, c):
        self.R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3)
        self.rs = self.R200 / c
        self.rhos = M200 / (4 * np.pi * self.rs**3 * (np.log(1 + c) - c / (1 + c)))
    def M(self, r):
        x = r / self.rs
        return 4 * np.pi * self.rhos * self.rs**3 * (np.log(1 + x) - x / (1 + x))
    def rho(self, r):
        x = r / self.rs
        return self.rhos / (x * (1 + x)**2)

R = np.logspace(-3, 2.5, 3000)   # in units of R_e, later scaled

def sersic_profile(Mb, Re, n):
    p = 1 - 0.6097 / n + 0.05463 / n**2
    b = 2 * n - 1 / 3 + 0.009876 / n
    r = R * Re
    rho = (r / Re)**(-p) * np.exp(-b * (r / Re)**(1 / n))
    Mr = cumulative_trapezoid(4 * np.pi * r**2 * rho, r, initial=0) + 4 * np.pi * rho[0] * r[0]**3 / (3 - p)
    norm = Mb / Mr[-1]
    return r, rho * norm, Mr * norm

def jacobi(Mtot_fun, r, coma, Rd):
    gam = (np.log(coma.M(Rd * 1.001)) - np.log(coma.M(Rd / 1.001))) / (2 * np.log(1.001))
    target = (3 - gam) * coma.M(Rd) / Rd**3
    f = Mtot_fun / r**3 - target
    idx = np.where(np.diff(np.sign(f)) < 0)[0]
    if len(idx) == 0:
        return r[-1] if f[-1] > 0 else r[0]
    i = idx[0]
    return r[i] + (r[i + 1] - r[i]) * f[i] / (f[i] - f[i + 1])

def lowest_mu(r_all, qs_all, rhos_all, rJ, rho_ext, N=5000):
    rr = np.linspace(rJ / N, rJ, N)[:-1]
    h = rr[1] - rr[0]
    qs = np.interp(rr, r_all, qs_all); rho_s = np.interp(rr, r_all, rhos_all)
    Delta = U1(qs) / (4 * np.pi * G) - (rho_s + rho_ext) * SIG**2 + PEN
    d = KU / h**2 + (np.pi**2 / 4) * Delta
    e = -KU / 2 / h**2 * np.ones(len(rr) - 1)
    return eigh_tridiagonal(d, e, select='i', select_range=(0, 0), eigvals_only=True)[0]

def aperture_sigma(r, rho_star, g, beta, Rap):
    """Luminosity-weighted l.o.s. dispersion inside projected radius Rap (spherical Jeans, constant beta)."""
    integrand = rho_star * r**(2 * beta) * g
    tail = trapezoid(integrand, r) - cumulative_trapezoid(integrand, r, initial=0)
    ok = rho_star > 1e-200 * rho_star.max()
    sr2 = np.where(ok, tail / np.where(ok, rho_star * r**(2 * beta), 1.0), 0.0)
    Rp = np.logspace(np.log10(r[0] * 2), np.log10(Rap), 200)
    num = np.zeros_like(Rp); den = np.zeros_like(Rp)
    for i, Rpi in enumerate(Rp):
        z = np.logspace(-4, np.log10(r[-1]), 600) * 1.0
        z = np.concatenate(([0.0], z))
        rz = np.sqrt(Rpi**2 + z**2)
        rho_z = np.interp(rz, r, rho_star); s_z = np.interp(rz, r, sr2)
        den[i] = 2 * trapezoid(rho_z, z)
        num[i] = 2 * trapezoid((1 - beta * Rpi**2 / rz**2) * rho_z * s_z, z)
    w = 2 * np.pi * Rp
    return np.sqrt(trapezoid(w * num, Rp) / trapezoid(w * den, Rp))

def predict(row, coma, Rd, beta, ML=None, mode="law", gext=0.0):
    L = float(row["L_1e8"]) * 1e8; Re = float(row["Re_kpc"]); n = float(row["n"])
    ML = float(row["ML"]) if ML is None else ML
    Mb = ML * L
    r, rho_star, Mr = sersic_profile(Mb, Re, n)
    gb = G * Mr / r**2
    q = q_law(gb)
    Mc = q * r**2 / G
    Mtot = Mr + Mc
    rJ = jacobi(Mtot, r, coma, Rd)
    McJ = np.interp(rJ, r, Mc)
    if mode == "law":
        Mc_eff = np.minimum(Mc, McJ)
    elif mode == "collapse":
        Mc_eff = np.minimum(np.interp(np.minimum(2 * r, r[-1]), r, Mc), McJ)
    elif mode == "efe":
        Gt = np.sqrt(gb**2 + gext**2)
        Mc_eff = np.minimum(gb * q_law(Gt) / Gt * r**2 / G, McJ)
    g = G * (Mr + Mc_eff) / r**2
    Rap = 0.5 * Re if row["central"] == "1" else Re
    return aperture_sigma(r, rho_star, g, beta, Rap), rJ, (r, q, Mc)

def polarisable(row, coma, Rd):
    L = float(row["L_1e8"]) * 1e8; Re = float(row["Re_kpc"]); n = float(row["n"])
    r, rho_star, Mr = sersic_profile(float(row["ML"]) * L, Re, n)
    gb = G * Mr / r**2; q = q_law(gb)
    rho_s = np.gradient(q * r**2, r) / (4 * np.pi * G * r**2)
    rJ = jacobi(Mr + q * r**2 / G, r, coma, Rd)
    rho_ext = (1 - FB) * coma.rho(Rd)
    mu = lowest_mu(r, q, np.clip(rho_s, 0, None), rJ, rho_ext)
    Vflat = (G * Mr[-1] * A0)**0.25
    return mu < 0, rJ, Vflat

rows = [r for r in csv.DictReader(l for l in open("/home/claude/gkr/dossier_1126/data/freundlich22_table1.csv") if not l.startswith("#"))]

for M200 in (1.3e15, 1.0e15, 2.0e15):
    coma = NFW(M200, 4.0)
    for dcol in ("dmean_kpc", "d_kpc"):
        say(f"=== Coma M200={M200:.1e}, c=4, distance column {dcol} ===")
        res = {"law0": [], "law5": [], "col0": [], "col5": [], "efe0": []}
        npol = 0
        for row in rows:
            Rd = float(row[dcol])
            pol, rJ, Vf = polarisable(row, coma, Rd)
            npol += pol
            s_obs = float(row["sigma"]); e_obs = float(row["sigma_err"])
            preds = {}
            for key, beta, mode in (("law0", 0.0, "law"), ("law5", 0.5, "law"), ("col0", 0.0, "collapse"), ("col5", 0.5, "collapse")):
                sp, _, _ = predict(row, coma, Rd, beta, mode=mode)
                ML = float(row["ML"]); dML = float(row["ML_err"])
                if dML > 0:
                    sp_hi, _, _ = predict(row, coma, Rd, beta, ML=ML + dML, mode=mode)
                    e_pred = abs(sp_hi - sp)
                else:
                    e_pred = 0.0
                preds[key] = sp
                res[key].append(((sp - s_obs) / np.sqrt(e_obs**2 + e_pred**2))**2)
            gext = G * coma.M(Rd) / Rd**2
            sp_e, _, _ = predict(row, coma, Rd, 0.0, mode="efe", gext=gext)
            res["efe0"].append(((sp_e - s_obs) / e_obs)**2)
            if M200 == 1.3e15:
                say(f"{row['name']:20s} Vflat={Vf:5.1f} rJ={rJ:5.1f} kpc pol={pol!s:5s} obs={s_obs:4.0f}+-{e_obs:<3.0f} "
                    f"law(b0)={preds['law0']:5.1f} law(b.5)={preds['law5']:5.1f} collapse(b0)={preds['col0']:5.1f} "
                    f"collapse(b.5)={preds['col5']:5.1f} efe(b0)={sp_e:5.1f}")
        for k, v in res.items():
            v = np.array(v)
            say(f"  {k}: chi2={v.sum():.1f} within1sig={int((v <= 1).sum())} within2sig={int((v <= 4).sum())} "
                f"chi2 without J130005={np.sort(v)[:-1].sum():.1f}")
        say(f"  polarisable (birth criterion): {npol}/11")

open("/home/claude/gkr/dossier_1126/E/out_e1126.txt", "w").write("\n".join(out) + "\n")
