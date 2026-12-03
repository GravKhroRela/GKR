# V 837 -- percolation des ilots lies et croissance tardive. Code independant (V).
import numpy as np, sys
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import erfc

G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22; c = 2.998e8
a0 = 1.132e-10; B = 6 * a0
h = 0.674; H0 = 67.4e3 / Mpc
Om, Ob, OL, ns, s8 = 0.315, 0.049, 0.685, 0.965, 0.811
rhoc0 = 3 * H0**2 / (8 * np.pi * G)
rhoL = OL * rhoc0
zacc = (2 * OL / Om)**(1 / 3) - 1

def E2(a): return Om * a**-3 + OL
def rhom(z): return Om * rhoc0 * (1 + z)**3
def rhob(z): return Ob * rhoc0 * (1 + z)**3

# ---- loi GKR
def Dy(y): return y * (np.sqrt(1 + 9 * y * y) - 3 * y)
def loi(gb):
    gb = np.atleast_1d(gb).astype(float); out = np.empty_like(gb)
    for i, g in enumerate(gb):
        f = lambda y: 2 * B * (y - Dy(y)) - g
        hi = 1.0
        while f(hi) < 0: hi *= 2
        y = brentq(f, 0.0, hi, xtol=1e-300, rtol=1e-14)
        out[i] = B * (2 * y - Dy(y))
    return out

# ---- BBKS
Gam = Om * h * np.exp(-Ob * (1 + np.sqrt(2 * h) / Om))
def T(k):  # k en 1/Mpc
    q = k / (Gam * h)
    return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q)**2 + (5.46 * q)**3 + (6.71 * q)**4)**-0.25
lnk = np.linspace(np.log(1e-5), np.log(1e3), 6000); kk = np.exp(lnk)
Pk0 = kk**ns * T(kk)**2
def W(x): return 3 * (np.sin(x) - x * np.cos(x)) / x**3
def sig2raw(R): return np.trapezoid(Pk0 * W(kk * R)**2 * kk**3, lnk) / (2 * np.pi**2)
Anorm = s8**2 / sig2raw(8 / h)
def sigR(R): return np.sqrt(Anorm * sig2raw(R))  # R en Mpc comobiles, z=0

# ---- croissance LCDM (D(a=1)=1)
def dlnH(a): return -1.5 * Om * a**-3 / E2(a)
def Omega_m(a): return Om * a**-3 / E2(a)
def rhs_lcdm(x, u):
    a = np.exp(x); d, dp = u
    return [dp, -(2 + dlnH(a)) * dp + 1.5 * Omega_m(a) * d]
xi = np.log(1e-3)
solL = solve_ivp(rhs_lcdm, [xi, 0], [1e-3, 1e-3], rtol=1e-10, atol=1e-14, dense_output=True)
D1 = solL.y[0, -1]
def DL(z): return solL.sol(np.log(1 / (1 + z)))[0] / D1
def fL(z): d, dp = solL.sol(np.log(1 / (1 + z))); return dp / d

# ---- Sheth-Tormen
aST, pST, AST, dc = 0.707, 0.3, 0.3222, 1.686
lnMg = np.linspace(np.log(1e6), np.log(1e17), 1500); Mg = np.exp(lnMg)
RL = (3 * Mg * Msun / (4 * np.pi * Om * rhoc0))**(1 / 3) / Mpc
sigM0 = np.array([sigR(r) for r in RL])
def fST(nu): return AST * np.sqrt(2 * aST / np.pi) * (1 + (aST * nu * nu)**-pST) * nu * np.exp(-aST * nu * nu / 2)
def ST(z):
    s = sigM0 * DL(z); nu = dc / s
    dlnnu_dlnM = -np.gradient(np.log(s), lnMg)
    # dn/dlnM (comobile, par m^3)
    dndlnM = Om * rhoc0 / (Mg * Msun) * fST(nu) * dlnnu_dlnM
    return nu, dndlnM
def fhot(z, Mmin=10**13.5):
    nu, dn = ST(z)
    m = Mg >= Mmin
    return np.trapezoid((dn * Mg * Msun)[m], lnMg[m]) / (Om * rhoc0)
def fcoll_tot(z):
    nu, dn = ST(z); return np.trapezoid(dn * Mg * Msun, lnMg) / (Om * rhoc0)

# ---- E1
def rhoc(z): return rhoc0 * E2(1 / (1 + z))
def cDM(M): return 10**(0.905 - 0.101 * np.log10(M * h / 1e12))
def mfun(x): return np.log(1 + x) - x / (1 + x)
def r0_halo(M, z, trunc=None, cfun=cDM):
    R200 = (3 * M * Msun / (4 * np.pi * 200 * rhoc(z)))**(1 / 3)
    cc = cfun(M); rs = R200 / cc
    def Mn(r):
        rr = r if trunc is None else min(r, trunc * R200)
        return M * Msun * mfun(rr / rs) / mfun(cc)
    d = 2 * rhoL - rhom(z)
    if d <= 0: return np.inf, R200
    f = lambda r: Mn(r) - 4 * np.pi / 3 * d * r**3
    lo = R200 * 1e-3; hi = R200
    while f(hi) > 0: hi *= 2
    return brentq(f, lo, hi, rtol=1e-12), R200
def E1(z, Mmin=1e10, trunc=None, cfun=cDM):
    nu, dn = ST(z); m = Mg >= Mmin
    r0 = np.array([r0_halo(M, z, trunc, cfun)[0] for M in Mg[m]])
    V = 4 * np.pi / 3 * (r0 * (1 + z))**3  # comobile
    Q = np.trapezoid(dn[m] * V, lnMg[m])
    return Q, 1 - np.exp(-Q)

# ---- E2
def E2frac(R, z, hot=True, Mhot=10**13.5):
    if z >= zacc: return 0.0, 0.0, 0.0
    t = 2 * rhoL / rhom(z)
    sR = sigR(R) * DL(z); s2 = np.log(1 + sR**2); s = np.sqrt(s2)
    FV = 0.5 * erfc((np.log(t) + s2 / 2) / (np.sqrt(2) * s))
    FM = 0.5 * erfc((np.log(t) - s2 / 2) / (np.sqrt(2) * s))
    fh = fhot(z, Mhot) if hot else 0.0
    return FV, FM, max(FM - fh, 0.0)

# ---- partie B
R8 = 8 / h * Mpc
def mu_s(z, delta):
    Rp = R8 / (1 + z)
    gL = 4 * np.pi / 3 * G * rhom(z) * delta * Rp
    gb = 4 * np.pi / 3 * G * rhob(z) * delta * Rp
    return loi(gb)[0] / gL, gb, gL
