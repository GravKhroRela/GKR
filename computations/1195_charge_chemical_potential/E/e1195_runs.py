"""Dossier 1195 / E: runs quoted in ANALYTIQUE.md (executed in the shared compute kernel, 17 Dec 2026).

Q1b Delta mu_c profile; Q2 envelope check -d eps/db = g_bar, -d eps/dh = g_mob; Q3 adiabatic response;
condition-2 preview on SPARC with g_bar = b + max(h, p), undiluted charge.
"""
import os
import sys
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, "/home/claude/gkr/dossier_1195/E")
sys.path.insert(0, "/home/claude/gkr/dossier_1193/E")
import e1195 as E  # noqa: E402

G, A0 = E.G, E.A0


def q1b():
    ms, rd = 6e10, 3.0
    m200, _ = E.galaxy(ms, rd)
    r = np.logspace(-1, np.log10(300), 3000)
    b = G * E.mb_enc(r, ms, rd) / r ** 2 / A0
    p = E.pstar(b)
    for D in (1, 2, 3):
        h = G * E.nfw_mass(r, m200)[0] / r ** 2 / A0 / D
        integrand = np.where(h < p, A0 * (b - E.vprime(h)), 0.0)
        dmu = np.array([np.trapezoid(integrand[i:], r[i:]) for i in range(len(r))])
        print(D, (h < p).mean(), [dmu[np.argmin(abs(r - x))] for x in (1, 10, 50)])


def q2_envelope():
    worst = [0, 0]
    for b0 in np.logspace(-3, 1.5, 25):
        for h0 in np.logspace(-3, 0, 25) * 0.999:
            if abs(h0 - E.pstar(b0)[0]) < 1e-4:
                continue
            d = 1e-7
            db = -(E.eps(np.array([b0 + d]), np.array([h0])) - E.eps(np.array([b0 - d]), np.array([h0])))[0] / (2 * d)
            dh = -(E.eps(np.array([b0]), np.array([h0 + d])) - E.eps(np.array([b0]), np.array([h0 - d])))[0] / (2 * d)
            gb = E.g_bar(np.array([b0]), np.array([h0]))[0]
            gm = E.g_mob(np.array([b0]), np.array([h0]))[0]
            worst = [max(worst[0], abs(db - gb) / gb), max(worst[1], abs(dh - gm) / gm)]
    print(worst)


def q3_adiabatic(ms, rd, capped):
    m200, r200 = E.galaxy(ms, rd, capped)
    ri = np.logspace(-1, np.log10(r200), 400)
    mc = E.nfw_mass(ri, m200)[0]
    j2 = ri * G * (E.mb_enc(ri, ms, rd) + mc)
    rf = np.empty_like(ri)
    for k, (J, M) in enumerate(zip(j2, mc)):
        def f(r):
            b = G * E.mb_enc(r, ms, rd) / r ** 2 / A0
            h = G * M / r ** 2 / A0
            return r ** 3 * A0 * E.g_mob(np.array([b]), np.array([h]))[0] - J
        lo, hi = ri[k] * 0.999, ri[k] * 1e3
        rf[k] = brentq(f, lo, hi) if f(lo) < 0 < f(hi) else ri[k]
    R = np.logspace(0, 2, 200)
    h_i = G * E.nfw_mass(R, m200)[0] / R ** 2 / A0
    h_f = G * np.interp(R, rf, mc, left=0) / R ** 2 / A0
    p = E.pstar(G * E.mb_enc(R, ms, rd) / R ** 2 / A0)
    return (h_i / p).max(), (h_f / p).max(), np.median(rf / ri), (h_f <= p).mean()


if __name__ == "__main__":
    q1b()
    q2_envelope()
    for ms, rd in ((6e10, 3.0), (1e10, 2.0), (1e9, 1.0)):
        for capped in (True, False):
            print(ms, capped, q3_adiabatic(ms, rd, capped))
