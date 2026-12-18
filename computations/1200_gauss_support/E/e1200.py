"""Dossier 1200 / E: Gauss law of the support (v26). Units: kpc, km/s, Msun; fields in a0 where stated.

Q3: delta from structural deviations; deep law y = delta*x + v'(x); observational bounds.
Q4: four-configuration mutual energy of two Plummer charge spheres with the cubic support residual.
Q5: rotor potential U1 by Legendre transform; Clifford 4-state ground energy.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

G = 4.30091e-6
A0 = 3493.0


def vprime(x):
    x = np.asarray(x, float)
    return 2 * x * (1 / np.sqrt(1 - np.minimum(x, 1 - 1e-15)) - 1)


def V(x):
    s = np.sqrt(1 - np.minimum(np.asarray(x, float), 1 - 1e-15))
    return (1 - s) ** 3 * (5.0 / 3 + s)


def U1_closed(p):
    s = np.sqrt(1 - p)
    return p ** 2 * (4 * (2 + s) / (3 * (1 + s) ** 2) - 0.5)


def x_of_y(y, delta):
    """Positive root of y = delta*x + v'(x) on (0,1) (branch connected to y > 0)."""
    f = lambda x: delta * x + float(vprime(x)) - y
    lo, hi = 1e-300, 1 - 1e-14
    xs = np.logspace(-14, np.log10(1 - 1e-12), 4000)
    vals = np.array([f(x) for x in xs])
    idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    return brentq(f, xs[i], xs[i + 1], xtol=1e-16)


def g_ratio(y, delta):
    """g/g_law for baryon field y (units a0)."""
    x = x_of_y(y, delta)
    x0 = x_of_y(y, 0.0)
    return (y + x) / (y + x0)


# --- offset (non-tangent) rotors: c_eps = <eps/(Delta+eps)>, uniform Delta in [0,1/3]
def c_eps(eps):
    return 3 * eps * np.log(1 + 1 / (3 * eps))


def law_offset(yr, eps):
    """b = 12 F'(y), p = 6 (y - F'(y)) with F'(y) = <y (1 - Delta / sqrt(y^2 + (Delta+eps)^2))>."""
    Fp = lambda y: 3 * quad(lambda D: y * (1 - D / np.sqrt(y * y + (D + eps) ** 2)), 0, 1 / 3, limit=200)[0]
    out = []
    for y in np.atleast_1d(yr):
        fp = Fp(y)
        out.append((12 * fp, 6 * (y - fp)))
    return np.array(out)


# --- Plummer fields
def plummer_field(m, a, x, y, z, x0):
    dx = x - x0
    r2 = dx * dx + y * y + z * z
    fac = -G * m / (r2 + a * a) ** 1.5
    return fac * dx, fac * y, fac * z


def mutual_cubic(mA, mB, a, xA, xB, L, n=401, full=True):
    """(1/4piG) int [Vphys(|qA+qB|) - Vphys(|qA|) - Vphys(|qB|)] dV on a cylindrical grid (axisymmetric about x).
    Vphys(q) = a0^2 V(q/a0)."""
    xs = np.linspace(min(xA, xB) - L, max(xA, xB) + L, n)
    rs = np.concatenate([[0.0], np.logspace(-3, np.log10(L), n)])
    X, R = np.meshgrid(xs, rs, indexing="ij")
    ax, ar, _ = plummer_field(mA, a, X, R, 0 * R, xA)
    bx, br, _ = plummer_field(mB, a, X, R, 0 * R, xB)
    qa = np.hypot(ax, ar)
    qb = np.hypot(bx, br)
    qt = np.hypot(ax + bx, ar + br)
    f = lambda q: A0 ** 2 * V(q / A0) if full else q ** 3 / (3 * A0)
    integrand = (f(qt) - f(qa) - f(qb)) * 2 * np.pi * R
    val = np.trapezoid(np.trapezoid(integrand, rs, axis=1), xs)
    return val / (4 * np.pi * G)


def clifford_ground(yvec, D):
    s1 = np.array([[0, 1], [1, 0]], complex)
    s2 = np.array([[0, -1j], [1j, 0]])
    s3 = np.array([[1, 0], [0, -1]], complex)
    I2 = np.eye(2)
    Gm = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s3, I2)]
    M = sum(yvec[i] * Gm[i] for i in range(3)) + D * Gm[3]
    y2 = float(np.dot(yvec, yvec))
    H = 0.5 * (y2 + 2 * D * D) * np.eye(4) + D * M
    return np.linalg.eigvalsh(H).min(), 0.5 * (np.sqrt(y2 + D * D) - D) ** 2
