"""Dossier 1124 (E): v26 phase selection in clusters and state of member galaxies.

Units: kpc, km/s, Msun. Energy densities in Msun (km/s)^2 / kpc^3.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh_tridiagonal

G = 4.30091e-6          # kpc (km/s)^2 / Msun
A0 = 3493.0             # (km/s)^2 / kpc  (1.132e-10 m/s^2)
SIG = 248.0             # km/s
KU = 6.1e12             # Msun (km/s)^2 / kpc
H = 0.7
RHO_CRIT = 277.5 * H**2  # Msun / kpc^3
RHO_C_MEAN = 0.26 * RHO_CRIT
FB = 0.156

out = []
def say(s=""):
    print(s); out.append(s)

def U1(p):
    """Rotor cost (4 pi G U1), (km/s)^4/kpc^2; inf beyond a0."""
    p = np.asarray(p, float)
    x = np.clip(p / A0, 0, 1)
    s = np.sqrt(1 - x)
    val = p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
    return np.where(p > A0, np.inf, val)

def c200(M200):
    # Dutton & Maccio 2014, NFW, M200c, z = 0 ; M in h^-1 Msun
    return 10**(0.905 - 0.101 * np.log10(M200 * H / 1e12))

class NFW:
    def __init__(self, M200, frac=1.0):
        self.M200 = M200
        self.R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3)
        self.c = c200(M200)
        self.rs = self.R200 / self.c
        self.mc = np.log(1 + self.c) - self.c / (1 + self.c)
        self.rhos = M200 / (4 * np.pi * self.rs**3 * self.mc)
        self.frac = frac
    def M(self, r):
        x = r / self.rs
        return self.frac * 4 * np.pi * self.rhos * self.rs**3 * (np.log(1 + x) - x / (1 + x))
    def Mtot(self, r):
        x = r / self.rs
        return 4 * np.pi * self.rhos * self.rs**3 * (np.log(1 + x) - x / (1 + x))
    def rho(self, r):
        x = r / self.rs
        return self.frac * self.rhos / (x * (1 + x)**2)
    def q(self, r):
        return G * self.M(r) / r**2
    def R_delta(self, d):
        f = lambda r: self.Mtot(r) / (4 / 3 * np.pi * r**3) - d * RHO_CRIT
        return brentq(f, 1e-3 * self.R200, 10 * self.R200)

def M200_from_M500(M500):
    f = lambda lm: (lambda h: h.Mtot(h.R_delta(500)) - M500)(NFW(10**lm))
    return 10**brentq(f, 10, 17)

# ---------------- Q1 ----------------
say("=== Q1: inherited NFW halo of charge (charge fraction 1 - f_b and 1) ===")
for frac in (1 - FB, 1.0):
    say(f"-- charge fraction = {frac:.3f}")
    for M500 in (5e12, 1.2e13, 2.5e13):
        M200 = M200_from_M500(M500)
        h = NFW(M200, frac)
        R500 = h.R_delta(500)
        r = np.logspace(np.log10(0.01 * R500), np.log10(5 * R500), 4000)
        cost = U1(h.q(r)) / (4 * np.pi * G)
        gain = h.rho(r) * SIG**2
        res = []
        for k in (6.3, 12.6, 25.1):
            pen = k * RHO_C_MEAN * SIG**2
            pol = cost - gain + pen < 0
            if pol.any():
                rr = r[pol]
                res.append(f"k={k}: pol {rr.min()/R500:.3f}-{rr.max()/R500:.3f} R500")
            else:
                res.append(f"k={k}: nowhere")
        say(f"M500={M500:.2e} (M200={M200:.2e}, R500={R500:.0f} kpc): " + "; ".join(res))
    for Mx in (1e14, 1e15):
        for label, M200 in (("M200", Mx), ("M500", M200_from_M500(Mx))):
            h = NFW(M200, frac)
            r = np.logspace(-1, 3.5, 20000)
            q = h.q(r)
            if q.max() < A0:
                say(f"  {label}={Mx:.0e}: q_max/a0 = {q.max()/A0:.2f} (never reaches a0)")
            else:
                say(f"  {label}={Mx:.0e}: q >= a0 for r < {r[q >= A0].max():.0f} kpc (q_max/a0={q.max()/A0:.2f})")

# ---------------- Q2 ----------------
say("")
say("=== Q2: member threshold V_min (cored isothermal charge, Jacobi truncation, gain incl. cluster charge) ===")

def member_mass(V, rc, r):
    return V**2 / G * (r - rc * np.arctan(r / rc))

def jacobi(V, rc, host, R):
    lr = np.log(R)
    gam = (np.log(host.Mtot(R * 1.001)) - np.log(host.Mtot(R / 1.001))) / (2 * np.log(1.001))
    target = (3 - gam) * host.Mtot(R) / R**3
    f = lambda rj: member_mass(V, rc, rj) / rj**3 - target
    if f(1e-3) <= 0:
        return 1e-3, gam          # core less dense than host mean: no bound domain
    return brentq(f, 1e-3, 1e4), gam

def lowest_mu(V, rc, rJ, rho_ext, N=6000):
    if rJ < 0.05:
        return np.inf
    r = np.linspace(rJ / N, rJ, N)[:-1]
    h = r[1] - r[0]
    rho_s = V**2 / (4 * np.pi * G * (r**2 + rc**2))
    qs = G * member_mass(V, rc, r) / r**2
    if np.any(qs >= A0):
        return -np.inf
    pen = 12.6 * RHO_C_MEAN * SIG**2
    Delta = U1(qs) / (4 * np.pi * G) - (rho_s + rho_ext) * SIG**2 + pen
    d = KU / 2 * 2 / h**2 + (np.pi**2 / 4) * Delta
    e = -KU / 2 / h**2 * np.ones(len(r) - 1)
    w = eigh_tridiagonal(d, e, select='i', select_range=(0, 0), eigvals_only=True)
    return w[0]

def vmin(rc, rJfun, rho_ext):
    f = lambda V: lowest_mu(V, rc, rJfun(V), rho_ext)
    lo, hi = 3.0, 400.0
    if f(lo) < 0:
        return lo
    if f(hi) > 0:
        return np.nan
    return brentq(f, lo, hi, xtol=0.05)

Vinf = np.sqrt(2 * G * KU / (np.pi * SIG**2))
say(f"V_inf (Hardy, analytic) = {Vinf:.2f} km/s")
for rc in (1.0, 3.0):
    for Rout in (100.0, 300.0):
        v = vmin(rc, lambda V: Rout, 0.0)
        fac = np.sqrt(1 + 4 * np.pi**2 / (np.log(Rout / rc) + 1.4)**2)
        say(f"isolated: rc={rc} kpc, R={Rout} kpc: V_min={v:.1f} km/s ; article factor x V_inf = {fac*Vinf:.1f}")

rows = []
for M200 in (1e14, 1e15, 1.5e15):
    host = NFW(M200)
    hc = NFW(M200, 1 - FB)
    for xR in (0.1, 0.2, 0.5, 1.0):
        R = xR * host.R200
        rho_ext = hc.rho(R)
        for rc in (1.0, 3.0):
            v = vmin(rc, lambda V: jacobi(V, rc, host, R)[0], rho_ext)
            v0 = vmin(rc, lambda V: jacobi(V, rc, host, R)[0], 0.0)
            rJ, gam = jacobi(v, rc, host, R)
            rows.append((M200, xR, rc, v, v0, rJ))
            say(f"M200={M200:.1e} R={xR:.1f}R200 ({R:.0f} kpc) rc={rc}: V_min={v:.1f} km/s "
                f"(without cluster-charge gain {v0:.1f}); r_J(V_min)={rJ:.1f} kpc; rho_cl/rho_s(r_J)="
                f"{rho_ext/(v**2/(4*np.pi*G*(rJ**2+rc**2))):.2f}")

# member law velocities for reference
say("")
for Mb in (1e8, 3e8, 1e9, 3e9, 1e10):
    say(f"isolated-law V_f for M_b={Mb:.0e}: {(G*Mb*A0)**0.25:.1f} km/s")

# ---------------- Q3 ----------------
say("")
say("=== Q3: tidal residual for a polarised member (law source g_b + T r) ===")
for M200, xR in ((1e15, 0.5), (1.5e15, 0.3), (1e14, 0.5)):
    host = NFW(M200)
    R = xR * host.R200
    gam = (np.log(host.Mtot(R * 1.001)) - np.log(host.Mtot(R / 1.001))) / (2 * np.log(1.001))
    T = (2 - gam) * G * host.Mtot(R) / R**3   # radial tidal gradient (km/s)^2/kpc^2
    gext = G * host.Mtot(R) / R**2
    for Mb, Re in ((1e8, 2.0), (3e8, 3.0), (1e10, 3.0)):
        gb = G * Mb / 2 / Re**2          # half mass inside R_e
        Vf = (G * Mb * A0)**0.25
        gtot = Vf**2 / Re
        say(f"M200={M200:.1e} R={xR}R200: g_ext/a0={gext/A0:.2f}; M_b={Mb:.0e}, R_e={Re}: "
            f"T*R_e/g_b={T*Re/gb:.3f}, T*R_e/g_total={T*Re/gtot:.4f}, g_ext/g_b={gext/gb:.1f}")

# ---------------- Q4 ----------------
say("")
say("=== Q4: central galaxy: radius where cluster charge field = central baryonic field ===")
for M200 in (3e12, 1e13, 3e13, 1e14, 3e14, 1e15):
    hc = NFW(M200, 1 - FB)
    Ms = 1.0e12 * (M200 / 3e14)**0.35          # assumption (BCG stellar mass - halo mass, slope ~0.35)
    Re = 4.0 * (Ms / 1e11)**0.8                  # assumption (size-mass of massive early types)
    a = Re / 1.815
    gb = lambda r: G * Ms * r**2 / (r + a)**2 / r**2
    f = lambda r: hc.q(r) - gb(r)
    rr = np.logspace(-1, 3.3, 3000)
    sgn = np.sign(f(rr))
    idx = np.where(np.diff(sgn) > 0)[0]
    rx = brentq(f, rr[idx[0]], rr[idx[0] + 1]) if len(idx) else np.nan
    say(f"M200={M200:.0e}: M*={Ms:.2e}, R_e={Re:.1f} kpc, r_x={rx:.1f} kpc = {rx/Re:.2f} R_e = "
        f"{rx/hc.R200:.3f} R200; g_b(r_x)/a0={gb(rx)/A0:.2f}")

open('/home/claude/gkr/dossier_1124/E/out_e1124.txt', 'w').write("\n".join(out) + "\n")
