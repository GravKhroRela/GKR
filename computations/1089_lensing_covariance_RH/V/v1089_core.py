"""V1089 core: law, mass models, ESD projection, data and chi2 (independent verifier V)."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

G = 6.674e-11
MSUN = 1.98847e30
PC = 3.0856775814913673e16
KPC = 1e3 * PC
MPC = 1e6 * PC
A0 = 1.132e-10
DATADIR = "data/astro/content/06_lensing_brouwer_mistele/brouwer/"

LOGM = [10.14, 10.57, 10.78, 10.96]
REX_INF = [228, 309, 490, 939]       # kpc, R_H infinite
REX_R200 = [112, 163, 266, 518]      # kpc, charge limited to R200
REX_FIN = [193, 263, 371, 550]       # kpc, R_H = 2.2 Mpc
RW = [434, 591, 761, 1040]           # kpc, domain radii
RH = 2.2 * MPC


# ---------------- law ----------------
def f_s(s):
    return 4 * (2 + s) / (3 * (1 + s) ** 2) - 0.5


def fprime_s(s):
    return -4 * (3 + s) / (3 * (1 + s) ** 3)


def U1p(p):
    """U1'(p) for 0<=p<a0."""
    s = np.sqrt(1 - p / A0)
    return 2 * p * f_s(s) + p ** 2 * fprime_s(s) * (-1.0 / (2 * A0 * s))


def kappa(p):
    s = np.sqrt(1 - p / A0)
    return 1 / s + 1 / s ** 3 - 1


def q_of_gb(gb):
    """Solve U1'(q) - q = gb, q in (0, a0)."""
    if gb <= 0:
        return 0.0
    # parametrize by s to keep precision near a0
    h = lambda s: U1p(A0 * (1 - s * s)) - A0 * (1 - s * s) - gb
    lo = 1e-12
    if h(lo) < 0:
        return A0 * (1 - lo * lo)
    s = brentq(h, lo, 1 - 1e-15, xtol=1e-15, rtol=1e-14)
    return A0 * (1 - s * s)


def dq_dgb(q):
    return 1.0 / (kappa(q) - 1.0)


# ---------------- mass models ----------------
class Model:
    """Enclosed 3D mass: point mass Mpt at centre + smooth part with dM/dr = dMdr(r) up to r_stop,
    zero beyond r_stop (constant enclosed mass)."""

    def __init__(self, Mgal, delta=0.0, r_stop=None, r_trunc=20 * MPC):
        self.Mgal = Mgal
        self.delta = delta
        self.r_stop = min(r_stop, r_trunc) if r_stop else r_trunc
        self.r_trunc = r_trunc

    def gfields(self, r):
        gb = G * self.Mgal / r ** 2
        x = gb + self.delta
        q = q_of_gb(x)
        return gb, x, q

    def dMdr(self, r):
        if r > self.r_stop:
            return 0.0
        gb, x, q = self.gfields(r)
        return 2 * r / G * (self.delta + q - gb * dq_dgb(q))

    def M3(self, r):
        """Enclosed 3D mass M(<r) (point mass included)."""
        rr = min(r, self.r_stop)
        gb, x, q = self.gfields(rr)
        return rr ** 2 * (gb + self.delta + q) / G


def esd(model, R):
    """ESD(R) = Sigma_bar(<R) - Sigma(R) in SI (kg/m^2) for a spherical model."""
    rs = model.r_stop
    # cylinder mass: M(R) + int_R^rs M'(r) (1 - sqrt(1-R^2/r^2)) dr
    Mcyl = model.M3(R)
    Sig = 0.0
    if rs > R:
        f = lambda lr: model.dMdr(np.exp(lr)) * (1 - np.sqrt(1 - (R / np.exp(lr)) ** 2)) * np.exp(lr)
        Mcyl += quad(f, np.log(R), np.log(rs), limit=400, epsabs=0, epsrel=1e-9)[0]
        # Sigma(R) = int_0^U M'(r)/(2 pi r^2) du, r = sqrt(R^2+u^2)
        U = np.sqrt(rs ** 2 - R ** 2)
        g = lambda u: model.dMdr(np.sqrt(R * R + u * u)) / (2 * np.pi * (R * R + u * u))
        # split in log-spaced pieces for accuracy
        edges = np.concatenate([[0.0], np.geomspace(1e-3 * R, U, 40)])
        Sig = sum(quad(g, a, b, limit=200, epsabs=0, epsrel=1e-9)[0] for a, b in zip(edges[:-1], edges[1:]))
    return Mcyl / (np.pi * R ** 2) - Sig


SIG_UNIT = MSUN / PC ** 2  # kg/m^2 per Msun/pc^2


# ---------------- models of the protocol ----------------
def law_charge_at(Mgal, r):
    """Charge mass required by the law inside r: r^2 q / G."""
    gb = G * Mgal / r ** 2
    return r ** 2 * q_of_gb(gb) / G


def build(model_id, ibin, dlogm=0.0, rex_set="main"):
    Mgal = 10 ** (LOGM[ibin] + dlogm) * MSUN
    if model_id == 1:
        return Model(Mgal)
    if model_id == 2:
        rex = (REX_INF if rex_set == "main" else REX_R200)[ibin] * KPC
        return Model(Mgal, r_stop=rex)
    if model_id == 3:
        rex_inf = (REX_INF if rex_set == "main" else REX_R200)[ibin] * KPC
        Mc = law_charge_at(Mgal, rex_inf)
        delta = G * Mc / (2 * RH ** 2)
        return Model(Mgal, delta=delta, r_stop=REX_FIN[ibin] * KPC)
    raise ValueError


# ---------------- data ----------------
def load_data():
    R, y, err = [], [], []
    for b in range(1, 5):
        d = np.loadtxt(DATADIR + f"Fig-3_Lensing-rotation-curves_Massbin-{b}.txt")
        R.append(d[:, 0]); y.append(d[:, 1] / d[:, 4]); err.append(d[:, 3] / d[:, 4])
    R = np.array(R); y = np.array(y); err = np.array(err)
    c = np.loadtxt(DATADIR + "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")
    mins = sorted(set(c[:, 0]))
    nr = R.shape[1]
    C = np.zeros((4 * nr, 4 * nr))
    for row in c:
        m = mins.index(row[0]); n = mins.index(row[1])
        i = int(np.argmin(abs(R[m] - row[2]))); j = int(np.argmin(abs(R[n] - row[3])))
        assert abs(R[m, i] / row[2] - 1) < 1e-3 and abs(R[n, j] / row[3] - 1) < 1e-3
        C[m * nr + i, n * nr + j] = row[4] / row[6]
    return R, y, err, C


def chi2(res, C, idx):
    sub = C[np.ix_(idx, idx)]
    r = res[idx]
    return float(r @ np.linalg.solve(sub, r))
