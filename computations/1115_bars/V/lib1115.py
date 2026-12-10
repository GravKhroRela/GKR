"""1115 V -- common tools: law, bar quadrupole, resonant absorption in a cold
oscillator medium (GKR charge), unit conversions. Units kpc, km/s, Msun."""
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6
A0 = 1.132e-10 * 3.0857e19 / 1e6          # 3493 (km/s)^2/kpc
GYR = 1.0227                              # 1 Gyr in kpc/(km/s)  (1 km/s/kpc = 1.0227 /Gyr)

def Vp(q):
    x = np.asarray(q) / A0
    return 2 * np.asarray(q) * ((1 - x) ** -0.5 - 1)

def Vpp(q):
    x = np.asarray(q) / A0
    return 2 * ((1 - x) ** -0.5 - 1) + x * (1 - x) ** -1.5

def q_of_gb(gb):
    gb = np.atleast_1d(gb).astype(float)
    out = np.zeros_like(gb)
    for i, g in enumerate(gb):
        if g > 0:
            out[i] = brentq(lambda q: Vp(q) - g, 1e-12, A0 * (1 - 1e-13), xtol=1e-12)
    return out

def q_of_g(gtot):
    """phantom field q given TOTAL g (g = g_b + q, g_b = V'(q))."""
    gtot = np.atleast_1d(gtot).astype(float)
    return np.array([brentq(lambda q: q + Vp(q) - g, 1e-12, min(g, A0 * (1 - 1e-13))) for g in gtot])

# ---------------- bar: Phi_b = Phi2(r) sin^2(theta) cos 2(phi - Omega_p t)
# Chiba & Schoenrich bar profile (Sormani et al. 2015 fit), here K = A v_c^2 / 2, rs = R_CR, b = 0.28:
#   Phi2(r) = -(A v_c^2/2) (r/R_CR)^2 [(b+1)/(b + r/R_CR)]^5
BB = 0.28
def Phi2(r, K, rs, b=None):
    b = BB if b is None else b
    x = r / rs
    return -K * x ** 2 * ((b + 1) / (b + x)) ** 5

def dPhi2(r, K, rs, b=None):
    b = BB if b is None else b
    x = r / rs
    return -K / rs * ((b + 1) ** 5) * (2 * x / (b + x) ** 5 - 5 * x ** 2 / (b + x) ** 6)

def bar_inertia(A, vc=229.0, RCR=6.6, ratio=1.24):
    """I_z of the baryonic bar: quadrupole matched at R_CR, (A-B) = 4 Phi2(R_CR) R_CR^3/(3G),
    I = ratio*(A-B), ratio = (a^2+b^2)/(a^2-b^2) = 1.24 for axis ratio 0.33."""
    AB = 4 * (A * vc ** 2 / 2) * RCR ** 3 / (3 * G)
    return ratio * AB

def K_from_bar(AminusB):
    """far-field m=2 coefficient K = 3G(A-B)/4, A=int rho x^2, B=int rho y^2."""
    return 0.75 * G * AminusB

# ---------------- resonant absorption by a non-rotating cold oscillator continuum
def roots(r, f):
    s = np.sign(f); idx = np.where(s[:-1] * s[1:] < 0)[0]
    out = []
    for i in idx:
        x = r[i] - f[i] * (r[i + 1] - r[i]) / (f[i + 1] - f[i])
        out.append((x, i))
    return out

def torque_round(r, rho, w_par, w_perp, Om_p, K, rs, m=2):
    """Torque (Msun (km/s)^2) given to a non-rotating cold 3D oscillator medium
    by the m=2 bar.  P = (pi/4) sum_i int dV rho |F_i|^2 delta(w_i - m Om_p), T = P/Om_p.
    Angular integrals: int sin^4 dOmega = 2pi*16/15 (radial force),
    int [(2 sin)^2 + (2 sin cos)^2] dOmega = 2pi*6.4 (theta, phi forces, x Phi2^2/r^2)."""
    w = m * Om_p
    T = 0.0; det = []
    for (wi, kind) in [(w_par, "par"), (w_perp, "perp")]:
        for x, i in roots(r, wi - w):
            dw = abs((wi[i + 1] - wi[i]) / (r[i + 1] - r[i]))
            rh = np.interp(x, r, rho)
            if kind == "par":
                F2 = 2 * np.pi * 16 / 15 * x ** 2 * dPhi2(x, K, rs) ** 2
            else:
                F2 = 2 * np.pi * 6.4 * Phi2(x, K, rs) ** 2
            P = np.pi / 4 * rh * F2 / dw
            T += P / Om_p
            det.append((kind, x, P / Om_p))
    return T, det

def torque_sheet(R, Sig, w_par, w_perp, Om_p, K, rs, m=2):
    """Same for a 2D non-rotating sheet in the midplane (theta = pi/2):
    F_R = Phi2', F_phi = 2 Phi2 / R ; dA = 2 pi R dR (the azimuthal average of cos^2 = 1/2
    is already inside the amplitude convention: |F|^2 is the squared amplitude)."""
    w = m * Om_p
    T = 0.0; det = []
    for (wi, kind) in [(w_par, "par"), (w_perp, "perp")]:
        for x, i in roots(R, wi - w):
            dw = abs((wi[i + 1] - wi[i]) / (R[i + 1] - R[i]))
            S = np.interp(x, R, Sig)
            F2 = dPhi2(x, K, rs) ** 2 if kind == "par" else (2 * Phi2(x, K, rs) / x) ** 2
            P = np.pi / 4 * S * 2 * np.pi * x * F2 / dw
            T += P / Om_p
            det.append((kind, x, P / Om_p))
    return T, det
