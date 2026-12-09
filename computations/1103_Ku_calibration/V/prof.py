"""Dossier 1103 - verifier V. Generalised NFW charge profiles from Read+2019 (rho150, gamma150, M200)."""
import sys, csv
sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *
from scipy.special import hyp2f1

H = 0.674
RHOCRIT = 277.5 * H**2            # Msun/kpc^3
K1 = np.pi * SIGS**2 / (2 * G)    # K = K1 Vinf^2
def vinf(K): return np.sqrt(K / K1)
DATA = "/home/claude/depot_gkr/data/astro/"

def rows(path):
    with open(path) as f:
        return [r for r in csv.DictReader(l for l in f if not l.startswith("#") and l.strip())]

def mu(x, g):
    """int_0^x t^(2-g) (1+t)^(g-3) dt"""
    return x**(3 - g) / (3 - g) * hyp2f1(3 - g, 3 - g, 4 - g, -x)

class GNFW:
    def __init__(self, rhos, rs, g):
        self.rhos, self.rs, self.g = rhos, rs, g
    def rho(self, r):
        x = r / self.rs
        return self.rhos * x**(-self.g) * (1 + x)**(self.g - 3)
    def M(self, r):
        return 4 * np.pi * self.rhos * self.rs**3 * mu(np.asarray(r) / self.rs, self.g)
    def slope(self, r):
        x = r / self.rs
        return -self.g - (3 - self.g) * x / (1 + x)

def r200(M200):
    return (3 * M200 / (4 * np.pi * 200 * RHOCRIT))**(1 / 3)

def fit(rho150, M200, g, r0=0.15):
    """(rho_s, r_s) reproducing rho(r0) and M(r200)=M200 for inner slope g."""
    R2 = r200(M200)
    def Mof(lrs):
        rs = np.exp(lrs); x0 = r0 / rs
        rhos = rho150 / (x0**(-g) * (1 + x0)**(g - 3))
        return np.log(4 * np.pi * rhos * rs**3 * mu(R2 / rs, g) / M200)
    a, b = np.log(1e-4), np.log(1e3)
    fa, fb = Mof(a), Mof(b)
    if fa * fb > 0:
        return None
    lrs = brentq(Mof, a, b, xtol=1e-12)
    rs = np.exp(lrs); x0 = r0 / rs
    return GNFW(rho150 / (x0**(-g) * (1 + x0)**(g - 3)), rs, g)

def fit_free(rho150, M200, gam, r0=0.15):
    """inner slope g chosen so that the LOCAL slope at r0 equals gam (3 conditions)."""
    def f(g):
        p = fit(rho150, M200, g, r0)
        return p.slope(r0) - gam
    gs = np.linspace(0.0, min(-gam, 2.0) - 1e-6, 60)
    vals = []
    for g in gs:
        try: vals.append(f(g))
        except Exception: vals.append(np.nan)
    vals = np.array(vals)
    for i in range(len(gs) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i+1]) and vals[i] * vals[i+1] <= 0:
            g = brentq(f, gs[i], gs[i+1], xtol=1e-10)
            return fit(rho150, M200, g, r0)
    return fit(rho150, M200, 0.0, r0)   # no solution: local slope shallower than any g>=0 allows -> cored g=0

def jacobi_R(p, rp, Vh=200.0, fac=2.0):
    f = lambda r: G * p.M(r) * rp**2 - fac * Vh**2 * r**3 / 1.0 if False else G * p.M(r) / r**3 - fac * Vh**2 / rp**2
    return brentq(f, 1e-4, 1e3)

def edge_R(p, thr=12.55):
    rw = thr * RHOBAR
    return brentq(lambda r: p.rho(r) - rw, 1e-3, 1e5)

def make_obj(p, R, n=500, relaxed=True, name=""):
    r = np.concatenate([[0.0], np.geomspace(min(1e-4 * p.rs, 1e-4 * R), R, n)])
    rho = np.zeros_like(r); rho[1:] = p.rho(r[1:])
    # node 0: use value at first nonzero node (integrable cusp; lumped volume ~0)
    rho[0] = rho[1]
    q = np.zeros_like(r); q[1:] = G * p.M(r[1:]) / r[1:]**2
    return Obj(r, rho, q, name, relaxed)

def read_table():
    T = rows(DATA + "read2019_table1.csv")
    S = {r["nom"]: r for r in rows(DATA + "dsph_847.csv")}
    alias = {"UMi": "UrsaMinor"}
    out = []
    for t in T:
        d = dict(name=t["name"], type=t["type"], R12=float(t["R12"]),
                 M200=float(t["M200"]) * 1e9, M200e=float(t["M200_err"]) * 1e9,
                 rho150=float(t["rho150"]) * 1e8, rep=float(t["rho150_ep"]) * 1e8, rem=float(t["rho150_em"]) * 1e8,
                 gam=float(t["gamma150"]))
        if t["type"] == "dSph":
            s = S[alias.get(t["name"], t["name"])]
            d.update(rp=float(s["rperi"]), rp_em=float(s["rperi_em"]), rp_ep=float(s["rperi_ep"]))
        out.append(d)
    return out

def profile(d, mode="read", rho150=None, M200=None):
    rho150 = d["rho150"] if rho150 is None else rho150
    M200 = d["M200"] if M200 is None else M200
    if mode == "read": return fit(rho150, M200, -d["gam"])
    if mode == "nfw": return fit(rho150, M200, 1.0)
    if mode == "free": return fit_free(rho150, M200, d["gam"])
