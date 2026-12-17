"""Q5 of dossier 1194: groups and clusters with the factor-2 rule.

Halo grid in M200 (Moster's halo mass), 10^12.5 .. 10^15.  NFW + Dutton & Maccio 2014 -> R500, M500.
Stars: Moster 2013 M*(M200), all inside R500 [P].  Hot gas: f_gas = 0.125 (M500/1e15)^0.135 [P], x 0.7, 1, 1.3.
Charge = LCDM dark matter inside R500: Mc = M500 - M* - Mgas [P].
Rule: g = b + max(p*(b), q/2) at R500; law: g* = b + p*(b); LCDM: n = b + q.
A second reading (grid in M500 instead of M200) is also given.
"""
import numpy as np
from scipy.optimize import brentq
import importlib.util

spec = importlib.util.spec_from_file_location("q4", "/home/claude/gkr/dossier_1194/V/q4_sparc.py")
q4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(q4)
G, CONV, RHOC = q4.G, q4.CONV, q4.RHOC


def r500_m500(M200):
    R2 = q4.R200_of(M200)
    c = q4.c200(M200)
    rs = R2 / c
    Menc = lambda r: M200 * q4.mu(r / rs) / q4.mu(c)
    R5 = brentq(lambda r: Menc(r) - 500 * RHOC * 4 / 3 * np.pi * r ** 3, 0.05 * R2, R2)
    return R5, Menc(R5)


def M200_from_M500(M500):
    return 10 ** brentq(lambda lm: np.log10(r500_m500(10 ** lm)[1]) - np.log10(M500), 11, 17)


def row(M200, fac):
    R5, M5 = r500_m500(M200)
    Ms = M200 * q4.moster_ratio(M200)
    Mg = fac * 0.125 * (M5 / 1e15) ** 0.135 * M5
    Mb = Ms + Mg
    Mc = M5 - Mb
    k = G / R5 ** 2 * CONV
    b, q = Mb * k, Mc * k
    p = q4.pstar(b)[0]
    g_rule = b + max(p, q / 2)
    M_law = (b + p) / k
    M_rule = g_rule / k
    return dict(M200=M200, M500=M5, R500=R5, Ms=Ms, Mg=Mg, Mb=Mb, Mc=Mc, b=b, q=q, p=p,
                M_law=M_law, M_rule=M_rule, ex=(M_rule - M_law) / Mg,
                regime="q/2" if q / 2 > p else "law")


lines = []
for reading in ["M200", "M500"]:
    lines.append(f"\n### grid read as {reading}")
    lines.append("| log M | gas x | M500 | R500 kpc | b (a0) | p* | q/2 | M_law/M500 | M_rule/M500 | (M_rule-M_law)/Mgas | regime | between law and LCDM | C5 band [0.2,1] |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for lm in [12.5, 13.0, 13.5, 14.0, 14.5, 15.0]:
        M200 = 10 ** lm if reading == "M200" else M200_from_M500(10 ** lm)
        for fac in [0.7, 1.0, 1.3]:
            r = row(M200, fac)
            between = r["M_law"] <= r["M_rule"] * (1 + 1e-12) and r["M_rule"] <= r["M500"]
            band = 0.2 <= r["ex"] <= 1.0
            lines.append(f"| {lm:.1f} | {fac} | {r['M500']:.3e} | {r['R500']:.0f} | {r['b']:.4f} | {r['p']:.4f} | {r['q']/2:.4f} | "
                         f"{r['M_law']/r['M500']:.3f} | {r['M_rule']/r['M500']:.3f} | {r['ex']:.3f} | {r['regime']} | "
                         f"{'yes' if between else 'no'} | {'yes' if band else 'no'} |")
txt = "\n".join(lines)
open("/home/claude/gkr/dossier_1194/V/q5_out.txt", "w").write(txt + "\n")
print(txt)
