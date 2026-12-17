"""Q5: direction of the effect on charge concentration. Adiabatic contraction (Blumenthal et al. 1986,
circular orbits, r*M(r) invariant) of the reference NFW charge in (a) Newton (LCDM) and (b) the rule's field.
Only the sign and rough size matter: [Ca], strong simplifications [P]."""
import os, sys
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import G, A0, pstar, m200_from_mstar, NFW

OUT = os.path.dirname(os.path.abspath(__file__))


def run(ms, mg, re_kpc):
    Mb = ms + mg
    h = NFW(m200_from_mstar(ms))
    a = re_kpc / 1.815
    Mbf = lambda r: Mb * r ** 2 / (r + a) ** 2           # final baryons: Hernquist [P]
    Mlaw = lambda r: r ** 2 * pstar(G * Mbf(r) / r ** 2)[0] / G
    Mi = lambda r: h.mass(r) * (1 + Mb / h.m200)          # initial: baryons trace the halo [P]
    ri = np.logspace(-0.5, np.log10(h.r200), 200)
    rfN, rfR = [], []
    for r0 in ri:
        J = r0 * Mi(r0)
        mc = h.mass(r0)
        fN = lambda lr: np.log(10 ** lr * (Mbf(10 ** lr) + mc) / J)
        fR = lambda lr: np.log(10 ** lr * (Mbf(10 ** lr) + max(mc, Mlaw(10 ** lr))) / J)
        rfN.append(10 ** brentq(fN, -4, 4))
        rfR.append(10 ** brentq(fR, -4, 4))
    rfN, rfR = np.array(rfN), np.array(rfR)
    mc = h.mass(ri)
    out = []
    for r in [1, 2, 5, 10, 20, 50]:
        McN = np.interp(r, rfN, mc)
        McR = np.interp(r, rfR, mc)
        g0 = h.g(r)
        gN = G * McN / r ** 2
        gR = G * McR / r ** 2
        pp = pstar(G * Mbf(r) / r ** 2)[0]
        out.append((r, g0 / A0, gN / A0, gR / A0, pp / A0))
    return h, out


def main():
    lines = ["Charge field g_c/a0 at radius r: NFW reference (no contraction) / contracted in Newton (LCDM) / contracted in the rule's field; and p*/a0",
             "Hypotheses [P]: Blumenthal adiabatic invariant r M(r), circular orbits, baryons initially trace the halo, final baryons Hernquist with R_e given."]
    for name, ms, mg, re in [("Voie lactée", 6e10, 1e10, 4.0), ("M*=1e9 (naine)", 1e9, 2e9, 2.0), ("M*=1e8", 1e8, 5e8, 1.0)]:
        h, out = run(ms, mg, re)
        lines.append(f"\n{name}: M200={h.m200:.2e}, c={h.c:.1f}")
        lines.append("| r kpc | g_c NFW | g_c AC Newton | g_c AC règle | p* |")
        lines.append("|---|---|---|---|---|")
        for r, a, b, c, d in out:
            lines.append(f"| {r} | {a:.3f} | {b:.3f} | {c:.3f} | {d:.3f} |")
    s = "\n".join(lines)
    print(s)
    open(os.path.join(OUT, "q5_summary.md"), "w").write(s)


if __name__ == "__main__":
    main()
