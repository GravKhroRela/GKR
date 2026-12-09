"""Dossier 1104 - verifier V. Inherited halo per baryonic-mass bin.

SHMR: Kravtsov et al. 2018 (Behroozi-type form), M200c row of their Table 3:
  log M1 = 11.39, log eps = -1.618, alpha = -1.795, delta = 4.345, gamma = 0.619
Concentration: Dutton & Maccio 2014, NFW, 200c, z=0: log c = 0.905 - 0.101 log(M200 / 1e12 h^-1 Msun)
Charge = 0.84 x NFW, domain wall where rho_charge = 12.55 rhobar_c.
Baryons: Hernquist sphere M_b r^2/(r+a)^2, a = 2 kpc (M_b/1e10)^0.3 (irrelevant at r >= 100 kpc).
"""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *

H = 0.674
RHOCRIT = 277.5 * H**2          # Msun/kpc^3
FC = 0.84
LM1, LEPS, AL, DE, GA = 11.39, -1.618, -1.795, 4.345, 0.619


def shmr_logMs(logMh):
    f = lambda x: -np.log10(10**(AL * x) + 1) + DE * (np.log10(1 + np.exp(x)))**GA / (1 + np.exp(10**(-x)))
    return LEPS + LM1 + f(logMh - LM1) - f(0.0)


def Mstar_of_Mb(Mb):
    return Mb / 1.4 if Mb / 1.4 > 1e10 else Mb / 2.0


def M200_of_Mb(Mb):
    ls = np.log10(Mstar_of_Mb(Mb))
    return 10**brentq(lambda x: shmr_logMs(x) - ls, 9.0, 15.5)


def c200_DM14(M200):
    return 10**(0.905 - 0.101 * np.log10(M200 * H / 1e12))


class Halo:
    def __init__(self, Mb):
        self.Mb = Mb
        self.M200 = M200_of_Mb(Mb)
        self.c = c200_DM14(self.M200)
        self.R200 = (3 * self.M200 / (4 * np.pi * 200 * RHOCRIT))**(1 / 3)
        self.rs = self.R200 / self.c
        m = lambda x: np.log(1 + x) - x / (1 + x)
        self.rhos = self.M200 / (4 * np.pi * self.rs**3 * m(self.c))
        self.a = 2.0 * (Mb / 1e10)**0.3
        self.Rw = brentq(lambda r: self.rho_c(r) - 12.55 * RHOBAR, self.rs, 100 * self.R200)
        self.Mc_tot = self.Mc(self.Rw)

    def rho_c(self, r):
        x = np.asarray(r) / self.rs
        return FC * self.rhos / (x * (1 + x)**2)

    def Mc(self, r):
        x = np.asarray(r) / self.rs
        return FC * 4 * np.pi * self.rhos * self.rs**3 * (np.log(1 + x) - x / (1 + x))

    def Mbar(self, r):
        r = np.asarray(r, dtype=float)
        return self.Mb * r**2 / (r + self.a)**2

    def gb(self, r):
        return G * self.Mbar(r) / np.asarray(r)**2

    def Mlaw(self, r):
        """charge mass enclosed at the law: r^2 psi_ph(g_b)/G."""
        r = np.atleast_1d(r)
        return r**2 * law_q(self.gb(r)) / G

    def rex(self):
        """A: law charge exhausts the whole domain inventory; B: law mass crosses inherited M_c(<r)."""
        rA = brentq(lambda r: self.Mlaw(r)[0] - self.Mc_tot, 1.0, 1e5)
        f = lambda r: self.Mlaw(r)[0] - self.Mc(r)
        rr = np.geomspace(5, 5000, 400); v = np.array([f(x) for x in rr])
        i = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
        rB = brentq(f, rr[i[-1]], rr[i[-1] + 1]) if len(i) else np.nan
        return rA, rB


MBS = [3e9, 1e10, 3e10, 6e10, 1e11]

if __name__ == "__main__":
    print("# Mb  M*  M200  c200  R200  rs  Rwall  Mc_tot  Vf  rexA(inventory)  rexB(local crossing)")
    for Mb in MBS:
        h = Halo(Mb)
        rA, rB = h.rex()
        Vf = (G * Mb * A0)**0.25
        print(f"{Mb:.0e} {Mstar_of_Mb(Mb):.2e} {h.M200:.3e} {h.c:5.2f} {h.R200:6.1f} {h.rs:6.2f} {h.Rw:7.1f} {h.Mc_tot:.3e} {Vf:6.1f} {rA:7.1f} {rB:7.1f}")
