"""Dossier 1139 (verifier V): static cluster host + GKR satellites.

Units: kpc, Msun, km/s. Time unit TU = 1 kpc/(km/s) = 0.9778 Gyr.
"""
import numpy as np
from scipy.special import erf

G = 4.30091e-6
A0 = 3493.0                    # (km/s)^2 / kpc
H0, OM, OL = 70.0, 0.30, 0.70
Z = 0.25
FB = 0.156
TU = 0.97779                   # Gyr per kpc/(km/s)
MSTAR = 1.5e12
FEX = 0.7


def rho_crit(z=Z):
    Hz = H0 * np.sqrt(OM * (1 + z) ** 3 + OL) / 1e3
    return 3 * Hz ** 2 / (8 * np.pi * G)


def c200_dm14(M200, z=Z):
    b = -0.101 + 0.026 * z
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z ** 1.21)
    return 10 ** (a + b * np.log10(M200 * (H0 / 100) / 1e12))


def re_shen(Ms):
    return 10 ** (0.56 * np.log10(Ms) - 5.54)


class Host:
    """charge = (1 - f_b) NFW + in-situ Hernquist seed; static, spherical."""

    def __init__(self, M200=1e15, Mseed=(1 - FEX) * MSTAR):
        self.M200 = M200
        self.c = c200_dm14(M200)
        self.r200 = (3 * M200 / (800 * np.pi * rho_crit())) ** (1 / 3)
        self.rs = self.r200 / self.c
        self.mc = np.log(1 + self.c) - self.c / (1 + self.c)
        self.Mn = (1 - FB) * M200 / self.mc          # charge normalisation
        self.Mseed = Mseed
        self.Re = re_shen(Mseed)
        self.a = self.Re / 1.8153
        # tables
        self.lr = np.linspace(np.log(1e-3), np.log(1e5), 8000)
        r = np.exp(self.lr)
        self.r = r
        Mc, Ms = self.Mch(r), self.Ms(r)
        rc, rs_ = self.rhoch(r), self.rhos(r)
        g = G * (Mc + Ms) / r ** 2
        # isotropic Jeans: rho sigma^2 = int_r^inf rho g dr
        def tailint(f):
            # cumulative from outside, in ln r
            y = f * r
            c = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(self.lr))])
            return c[-1] - c
        self.sig2_c = tailint(rc * g) / rc
        self.sig2_s = tailint(rs_ * g) / rs_
        self.lsig_c = 0.5 * np.log(np.maximum(self.sig2_c, 1e-30))
        self.lsig_s = 0.5 * np.log(np.maximum(self.sig2_s, 1e-30))
        self.lMtot = np.log(Mc + Ms)
        self.slope = np.gradient(self.lMtot, self.lr)
        self.lrho_c, self.lrho_s = np.log(rc), np.log(rs_)

    def Mch(self, r):
        x = r / self.rs
        return self.Mn * (np.log1p(x) - x / (1 + x))

    def rhoch(self, r):
        x = r / self.rs
        return self.Mn / (4 * np.pi * self.rs ** 3) / (x * (1 + x) ** 2)

    def Ms(self, r):
        return self.Mseed * r ** 2 / (r + self.a) ** 2

    def rhos(self, r):
        return self.Mseed * self.a / (2 * np.pi * r * (r + self.a) ** 3)

    def Mtot(self, r):
        return self.Mch(r) + self.Ms(r)

    def phi(self, r):
        return -G * self.Mn * np.log1p(r / self.rs) / r - G * self.Mseed / (r + self.a)

    def vc(self, r):
        return np.sqrt(G * self.Mtot(r) / r)

    def interp(self, tab, r):
        return np.interp(np.log(r), self.lr, tab)


def Vp(p):
    return 2 * p * ((1 - p / A0) ** -0.5 - 1)


def q_of_gb(gb):
    """Solve V'(q) = g_b, q in (0, a0), by bisection on t = q/a0."""
    gb = np.asarray(gb, float)
    lo, hi = np.zeros_like(gb), np.ones_like(gb)
    for _ in range(80):
        t = 0.5 * (lo + hi)
        f = Vp(A0 * t) - gb
        hi = np.where(f > 0, t, hi)
        lo = np.where(f > 0, lo, t)
    return A0 * 0.5 * (lo + hi)


RT = np.logspace(-3, 3.5, 3000)       # satellite radius table


class Sat:
    """Hernquist stars (Shen+03 R_e) + law charge M_ch(<r) = r^2 q / G with V'(q) = g_b."""

    def __init__(self, Ms, charge=True):
        self.Ms = Ms
        self.Re = re_shen(Ms)
        a = self.Re / 1.8153
        self.Mst = Ms * RT ** 2 / (RT + a) ** 2
        gb = G * self.Mst / RT ** 2
        self.Mchg = RT ** 2 * q_of_gb(gb) / G if charge else np.zeros_like(RT)
        self.m = self.Mst + self.Mchg
        self.lm_r3 = np.log(self.m / RT ** 3)    # decreasing
        assert np.all(np.diff(self.lm_r3) < 0)
        self.lRT = np.log(RT)

    def rJ(self, lk):
        """radius where m(<r)/r^3 = k (vectorised in ln k)."""
        return np.exp(np.interp(-lk, -self.lm_r3, self.lRT))

    def r_half_bound(self, rt):
        mb = np.interp(np.log(rt), self.lRT, self.m)
        return np.exp(np.interp(np.log(0.5 * mb), np.log(self.m), self.lRT))


def chandra_acc(host, R, v, m, lnL, F):
    """Chandrasekhar deceleration magnitude summed over charge and seed (local Maxwellians)."""
    lR = np.log(R)
    out = 0.0
    for lrho, lsig in ((host.lrho_c, host.lsig_c), (host.lrho_s, host.lsig_s)):
        rho = np.exp(np.interp(lR, host.lr, lrho))
        sig = np.exp(np.interp(lR, host.lr, lsig))
        X = v / (np.sqrt(2) * sig)
        out = out + rho * (erf(X) - 2 * X / np.sqrt(np.pi) * np.exp(-X * X))
    return F * 4 * np.pi * G ** 2 * m * lnL * out / v ** 2
