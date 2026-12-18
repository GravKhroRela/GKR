"""Runs for 1200 / E (Q3 delta bounds and offset rotors, Q4 four-configuration test, Q5 checks, Mistele bin 4).
Outputs are quoted in ANALYTIQUE.md."""
import sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar
sys.path.insert(0, "/home/claude/gkr/dossier_1200/E")
import e1200 as E  # noqa: E402

for y in [1e-2, 3e-2, 0.1]:
    dp = brentq(lambda d: np.log10(E.g_ratio(y, d)) + 0.026, 1e-5, 0.5)
    print("BTFR bound", y, dp)
for eps in [1e-4, 4e-4, 1e-3, 1e-2]:
    ys = np.logspace(-4, -2.3, 12)
    bp = E.law_offset(ys, eps)
    print("offset", eps, np.linalg.lstsq(np.vstack([bp[:, 1], bp[:, 1] ** 2]).T, bp[:, 0], rcond=None)[0])


def grid_x(R, L, n):
    pts = [np.linspace(-L, 4 * R + L, n)]
    for c in (0, R, 3 * R, 4 * R):
        off = np.logspace(-3, np.log10(L), n)
        pts += [c + off, c - off, [c]]
    return np.unique(np.concatenate(pts))


def emut(m, a, xA, xB, xs, rs):
    X, Rr = np.meshgrid(xs, rs, indexing="ij")
    ax, ar, _ = E.plummer_field(m, a, X, Rr, 0 * Rr, xA)
    bx, br, _ = E.plummer_field(m, a, X, Rr, 0 * Rr, xB)
    f = lambda q: E.A0 ** 2 * E.V(q / E.A0)
    integ = (f(np.hypot(ax + bx, ar + br)) - f(np.hypot(ax, ar)) - f(np.hypot(bx, br))) * 2 * np.pi * Rr
    return np.trapezoid(np.trapezoid(integ, rs, axis=1), xs) / (4 * np.pi * E.G)


for (m, a, R) in [(1e9, 2.0, 50.0), (1e10, 3.0, 50.0), (1e11, 5.0, 30.0)]:
    L = 30 * R
    xs = grid_x(R, L, 600)
    rs = np.concatenate([[0], np.logspace(-3, np.log10(L), 600)])
    dE = emut(m, a, 0, 4 * R, xs, rs) + emut(m, a, R, 3 * R, xs, rs) - emut(m, a, 0, 3 * R, xs, rs) - emut(m, a, R, 4 * R, xs, rs)
    print("four-config", m, dE, dE / (E.G * m * m / (12 * R)))
