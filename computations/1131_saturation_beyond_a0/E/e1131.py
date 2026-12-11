"""Dossier 1131 (E): saturation of the support beyond a0 -- selection numbers (Q2, Q3)."""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6; A0 = 3493.0; SIG = 248.0; H = 0.7
RHO_CRIT = 277.5 * H**2; RHO_C_MEAN = 0.26 * RHO_CRIT; FB = 0.156
PEN = 12.6 * RHO_C_MEAN * SIG**2
out = []
def say(s=""):
    print(s); out.append(s)

def U1(p):
    p = np.minimum(p, A0)
    s = np.sqrt(1 - p / A0)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)

def c200(M):
    return 10**(0.905 - 0.101 * np.log10(M * H / 1e12))

def nfw(M200, frac=1 - FB):
    c = c200(M200); R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3); rs = R200 / c
    m = lambda x: np.log(1 + x) - x / (1 + x)
    M = lambda r: frac * M200 * m(r / rs) / m(c)
    rho = lambda r: frac * M200 / (4 * np.pi * rs**3 * m(c)) / ((r / rs) * (1 + r / rs)**2)
    return R200, rs, M, rho

rho_sat = 13 * A0**2 / (24 * np.pi * G * SIG**2)
say(f"rho_sat = 13 a0^2/(24 pi G sigma*^2) = {rho_sat:.2e} Msun/kpc^3 (pen at coexistence = {PEN/SIG**2:.1e} Msun/kpc^3 equivalent)")

def M200_from_M500(M500):
    def f(lm):
        R200, rs, M, rho = nfw(10**lm, 1.0)
        R500 = brentq(lambda r: M(r) / (4 / 3 * np.pi * r**3) - 500 * RHO_CRIT, 1, 1e4)
        return M(R500) - M500
    return 10**brentq(f, 11, 17)

say("=== Q2: polarisable regions, saturated cost vs v26 barrier ===")
r = np.logspace(-1, 3.7, 6000)
for M200 in (1e13, 3e13, 1e14, 4e14, 1e15, 2e15):
    R200, rs, M, rho = nfw(M200)
    q = G * M(r) / r**2
    gain = rho(r) * SIG**2
    dS = U1(q) / (4 * np.pi * G) - gain + PEN
    dV = np.where(q >= A0, np.inf, dS)
    polS = r[dS < 0]; polV = r[dV < 0]
    rq = r[q >= A0].max() if (q >= A0).any() else 0
    fmt = lambda a: f"{a.min():.1f}-{a.max():.0f} kpc" if len(a) else "none"
    say(f"M200={M200:.0e} (R200={R200:.0f}): q>=a0 out to {rq:.0f} kpc; polarisable v26: {fmt(polV)}; with saturation: {fmt(polS)}")
for M500 in (5e12, 1.2e13, 2.5e13):
    M200 = M200_from_M500(M500)
    R200, rs, M, rho = nfw(M200)
    R500 = brentq(lambda x: nfw(M200, 1.0)[2](x) / (4 / 3 * np.pi * x**3) - 500 * RHO_CRIT, 1, 1e4)
    q = G * M(r) / r**2
    dS = U1(q) / (4 * np.pi * G) - rho(r) * SIG**2 + PEN
    dV = np.where(q >= A0, np.inf, dS)
    pS = r[dS < 0] / R500; pV = r[dV < 0] / R500
    f = lambda a: f"{a.min():.3f}-{a.max():.3f} R500" if len(a) else "none"
    say(f"M500={M500:.1e}: v26 {f(pV)} ; saturation {f(pS)}")

say("")
say("=== Q3c: Coma (M200 = 1.3e15) central domain vs UDG distances ===")
R200, rs, M, rho = nfw(1.3e15)
q = G * M(r) / r**2
dS = U1(q) / (4 * np.pi * G) - rho(r) * SIG**2 + PEN
rp = r[dS < 0].max() if (dS < 0).any() else 0
say(f"Coma central polarised domain radius (saturation) r_p = {rp:.0f} kpc; UDG projected distances 188-1809 kpc, mean 3D 868-2336 kpc")
say(f"  UDGs with projected d < r_p: {sum(1 for d in (1809,1457,524,535,553,475,317,188,941,398,937) if d < rp)}/11; with d_mean < r_p: {sum(1 for d in (2336,1995,1129,1139,1154,1088,960,868,1505,1024,1501) if d < rp)}/11")

say("")
say("=== Q3a: SPARC -- the law's phantom field q solves V'(q) = g_b, hence q < a0 always (V' diverges at a0): 0 points affected ===")
open("/home/claude/gkr/dossier_1131/E/out_e1131.txt", "w").write("\n".join(out) + "\n")
