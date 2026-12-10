"""1119 V -- McMillan (2017) baryons, midplane V_bar(R) by Hankel/Bessel integrals,
spherical enclosed baryon mass, the GKR law, Eilers et al. (2019) rotation curve.
Units: kpc, km/s, Msun.  G = 4.30091e-6 kpc (km/s)^2 / Msun."""
import numpy as np
from scipy.special import j0, j1
from scipy.optimize import brentq
from scipy.integrate import quad

G = 4.30091e-6
A0 = 1.132e-10 * 3.0857e19 / 1e6          # (km/s)^2/kpc  = 3493
GYR = 1.0227                              # 1 Gyr in kpc/(km/s)
PC3 = 1e9                                 # Msun/kpc^3 per Msun/pc^3
PC2 = 1e6

# McMillan 2017 (MNRAS 465, 76), best-fitting model, Table 2/3 values
MCM = dict(
    bulge=dict(rho0=98.4 * PC3, r0=0.075, rcut=2.1, alpha=1.8, q=0.5),
    thin=dict(S0=896 * PC2, Rd=2.50, zd=0.300),
    thick=dict(S0=183 * PC2, Rd=3.02, zd=0.900),
    HI=dict(S0=53.1 * PC2, Rd=7.0, Rm=4.0, zd=0.085),
    H2=dict(S0=2180 * PC2, Rd=1.5, Rm=12.0, zd=0.045),
    nfw=dict(rho0=0.00854 * PC3, rs=19.6),
)

# ---------------------------------------------------------------- k-space machinery
KG = np.concatenate([np.linspace(0, 2, 4001)[:-1], np.linspace(2, 150, 74001)[:-1], np.geomspace(150, 3000, 4000)])
RG = np.concatenate([np.linspace(1e-4, 30, 15001)[:-1], np.linspace(30, 120, 4501)])

def Sk_exp(S0, Rd, k=KG):
    return S0 * Rd ** 2 / (1 + (k * Rd) ** 2) ** 1.5

KGAS = 12.0

def Sk_hole(S0, Rd, Rm, k=KG):
    """Hankel transform int Sigma J0(kR) R dR of Sigma = S0 exp(-Rm/R - R/Rd), numerical."""
    S = S0 * np.exp(-Rm / RG - RG / Rd)
    w = np.gradient(RG) * RG * S
    out = np.zeros_like(k)
    idx = np.where(k <= KGAS)[0]          # smooth Sigma: transform negligible beyond KGAS (checked)
    for i0 in range(0, len(idx), 400):
        ii = idx[i0:i0 + 400]
        out[ii] = j0(np.outer(k[ii], RG)) @ w
    return out

def Zk_exp(zd, k=KG):
    return 1.0 / (1 + k * zd)

def Zk_sech2(zd, k=KG):
    """int sech^2(z/2zd)/(4zd) e^{-k|z|} dz (normalised vertical profile, McMillan gas)."""
    z = np.linspace(0, 40 * zd, 8001)
    w = np.gradient(z) * 2 / (4 * zd) / np.cosh(z / (2 * zd)) ** 2
    out = np.empty_like(k)
    for i0 in range(0, len(k), 2000):
        out[i0:i0 + 2000] = np.exp(-np.outer(k[i0:i0 + 2000], z)) @ w
    return out

def V2_disc(R, Sk, Zk):
    """midplane V^2 = R * 2 pi G int k J1(kR) S(k) Z(k) dk"""
    R = np.atleast_1d(R)
    wk = np.gradient(KG) * KG * Sk * Zk
    return np.array([r * 2 * np.pi * G * np.sum(j1(KG * r) * wk) for r in R])

def dV2_disc(R, Sk, Zk):
    """d(V^2)/dR in the midplane: d[R J1(kR)]/dR = k R J0(kR)."""
    R = np.atleast_1d(R)
    wk = np.gradient(KG) * KG * Sk * Zk
    return np.array([2 * np.pi * G * np.sum(KG * r * j0(KG * r) * wk) for r in R])

def rho_bulge(m, p=MCM["bulge"]):
    return p["rho0"] / (1 + m / p["r0"]) ** p["alpha"] * np.exp(-(m / p["rcut"]) ** 2)

def V2_bulge(R, p=MCM["bulge"], scale=1.0):
    """oblate spheroid, midplane (Binney & Tremaine eq. 2.132)."""
    e2 = 1 - p["q"] ** 2
    out = []
    for r in np.atleast_1d(R):
        f = lambda m: rho_bulge(m, p) * m ** 2 / np.sqrt(r ** 2 - m ** 2 * e2)
        out.append(4 * np.pi * G * p["q"] * quad(f, 0, r, limit=400, points=[p["r0"]])[0])
    return scale * np.array(out)

def M_bulge(p=MCM["bulge"]):
    return 4 * np.pi * p["q"] * quad(lambda m: rho_bulge(m, p) * m ** 2, 0, 50, limit=400, points=[p["r0"], 1])[0]

class Baryons:
    """McMillan 2017 baryons with optional scalings of stellar disc (thin+thick), bulge, gas."""
    def __init__(self, fdisc=1.0, fbulge=1.0, fgas=1.0):
        self.f = (fdisc, fbulge, fgas)
        th, tk, hi, h2 = MCM["thin"], MCM["thick"], MCM["HI"], MCM["H2"]
        self.parts = {
            "thin": (fdisc * Sk_exp(th["S0"], th["Rd"]), Zk_exp(th["zd"])),
            "thick": (fdisc * Sk_exp(tk["S0"], tk["Rd"]), Zk_exp(tk["zd"])),
            "HI": (fgas * Sk_hole(hi["S0"], hi["Rd"], hi["Rm"]), Zk_sech2(hi["zd"])),
            "H2": (fgas * Sk_hole(h2["S0"], h2["Rd"], h2["Rm"]), Zk_sech2(h2["zd"])),
        }
        self.fbulge = fbulge
        self.mass = dict(thin=fdisc * 2 * np.pi * th["S0"] * th["Rd"] ** 2,
                         thick=fdisc * 2 * np.pi * tk["S0"] * tk["Rd"] ** 2,
                         HI=2 * np.pi * self.parts["HI"][0][0], H2=2 * np.pi * self.parts["H2"][0][0],
                         bulge=fbulge * M_bulge())

    def V2_components(self, R):
        out = {k: V2_disc(R, *v) for k, v in self.parts.items()}
        out["bulge"] = V2_bulge(R, scale=self.fbulge)
        return out

    def dV2(self, R, h=1e-3):
        out = sum(dV2_disc(R, *v) for v in self.parts.values())
        R = np.atleast_1d(R)
        return out + (V2_bulge(R + h, scale=self.fbulge) - V2_bulge(np.maximum(R - h, 1e-6), scale=self.fbulge)) / (R + h - np.maximum(R - h, 1e-6))

    def V2(self, R):
        return sum(self.V2_components(R).values())

    def Menc_sph(self, r):
        """baryonic mass inside spheres of radius r (for the monopole force G M(<r)/r^2)."""
        th, tk, hi, h2 = MCM["thin"], MCM["thick"], MCM["HI"], MCM["H2"]
        fd, fb, fg = self.f
        def rho_disc(R, z):
            out = fd * th["S0"] / (2 * th["zd"]) * np.exp(-R / th["Rd"] - np.abs(z) / th["zd"])
            out += fd * tk["S0"] / (2 * tk["zd"]) * np.exp(-R / tk["Rd"] - np.abs(z) / tk["zd"])
            for p in (hi, h2):
                out += fg * p["S0"] / p["zd"] * np.exp(-p["Rm"] / np.maximum(R, 1e-6) - R / p["Rd"] - np.minimum(np.abs(z) / p["zd"], 600)) / (1 + np.exp(-np.minimum(np.abs(z) / p["zd"], 600))) ** 2
            return out
        res = []
        for rr in np.atleast_1d(r):
            # integrate in spherical coords (s, mu=cos theta), mu fine near 0 (thin discs)
            s = np.linspace(0, rr, 1201)[1:]
            mu = np.concatenate([np.linspace(0, 0.05, 1500), np.linspace(0.05, 1, 400)[1:]])
            S, MU = np.meshgrid(s, mu, indexing="ij")
            Rc = S * np.sqrt(1 - MU ** 2); Zc = S * MU
            dens = rho_disc(Rc, Zc)
            inner = np.trapezoid(dens, mu, axis=1) * 2          # both hemispheres
            Md = 2 * np.pi * np.trapezoid(inner * s ** 2, s)
            # bulge (spheroid): mass inside sphere, same quadrature
            Mb = 0.0
            if fb > 0:
                q = MCM["bulge"]["q"]
                s2 = np.geomspace(1e-5, rr, 1500)
                S2, MU2 = np.meshgrid(s2, np.linspace(0, 1, 801), indexing="ij")
                m = S2 * np.sqrt(1 - MU2 ** 2 + (MU2 / q) ** 2)
                inner2 = np.trapezoid(rho_bulge(m), np.linspace(0, 1, 801), axis=1) * 2
                Mb = fb * 2 * np.pi * np.trapezoid(inner2 * s2 ** 2, s2)
            res.append(Md + Mb)
        return np.array(res)

def V2_nfw(R, p=MCM["nfw"]):
    x = np.asarray(R) / p["rs"]
    M = 4 * np.pi * p["rho0"] * p["rs"] ** 3 * (np.log(1 + x) - x / (1 + x))
    return G * M / np.asarray(R)

def rho_nfw(r, p=MCM["nfw"]):
    x = np.asarray(r) / p["rs"]
    return p["rho0"] / (x * (1 + x) ** 2)

# ---------------------------------------------------------------- the GKR law
def Vp(q):
    x = np.asarray(q) / A0
    return 2 * np.asarray(q) * ((1 - x) ** -0.5 - 1)

def q_of_gb(gb):
    gb = np.atleast_1d(gb).astype(float)
    return np.array([brentq(lambda q: Vp(q) - g, 1e-14, A0 * (1 - 1e-15), xtol=1e-13) if g > 0 else 0.0 for g in gb])

# ---------------------------------------------------------------- Eilers et al. 2019
def V_eilers(R):
    return 229.0 - 1.7 * (np.asarray(R) - 8.122)

def Vpp(q):
    x = np.asarray(q) / A0
    return 2 * ((1 - x) ** -0.5 - 1) + x * (1 - x) ** -1.5

def rho_law(r, Vb2, dVb2):
    """law density, spherical: Mc = r^2 q/G -> rho = q/(2 pi G r) + q'/(4 pi G), q' = gb'/V''(q)."""
    gb = Vb2 / r
    q = q_of_gb(gb)
    dgb = dVb2 / r - Vb2 / r ** 2
    return q / (2 * np.pi * G * r) + dgb / Vpp(q) / (4 * np.pi * G), q

def rho_from_Vc(r, Vc2_tot, Vc2_bar):
    """spherical charge density needed: (4 pi G r^2)^-1 d(r (Vc^2 - Vbar^2))/dr."""
    Mc = r * (Vc2_tot - Vc2_bar) / G
    return np.gradient(Mc, r) / (4 * np.pi * r ** 2), Mc
