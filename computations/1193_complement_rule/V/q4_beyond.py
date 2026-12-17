"""Q4: beyond the halo, 100 kpc - 1 Mpc, with wall at 450 kpc and without.
Equivalent circular velocity and ESD of the equivalent spherical mass M_eff = r^2 g / G."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import G, A0, pstar, m200_from_mstar, NFW

OUT = os.path.dirname(os.path.abspath(__file__))
GALS = {"type Voie lactée": (6e10, 1e10), "M* = 1e10": (1e10, 5e9)}   # (M*, cold gas) [P]
RWALL = 450.0
RS_OUT = [100, 150, 200, 300, 400, 449, 451, 600, 800, 1000]


def g_rule(r, Mb, h, D=1.0, wall=None):
    gb = G * Mb / r ** 2            # point mass at r >= 100 kpc (disc scale ~ kpc) [P]
    gc = h.g(r) / D
    p = pstar(gb)
    g = gb + np.maximum(p, gc)
    if wall is not None:
        g = np.where(r > wall, gb + gc, g)
    return g


def esd(rgrid, Meff, Rs):
    """Delta Sigma(R) for spherical M_eff(r) given on rgrid (shells incl. negative jumps). Msun/pc^2"""
    rm = np.sqrt(rgrid[1:] * rgrid[:-1])
    dM = np.diff(Meff)
    M0 = Meff[0]
    def Mcyl(R):
        w = np.where(rm > R, 1 - np.sqrt(np.clip(1 - (R / rm) ** 2, 0, None)), 1.0)
        return M0 + np.sum(dM * w)
    out = []
    for R in Rs:
        eps = 1e-3 * R
        m = Mcyl(R)
        sig = (Mcyl(R + eps) - Mcyl(R - eps)) / (2 * eps) / (2 * np.pi * R)
        out.append((m / (np.pi * R ** 2) - sig) / 1e6)
    return np.array(out)


def main():
    lines = []
    rgrid = np.logspace(0, np.log10(5e4), 40000)  # 1 kpc .. 50 Mpc
    for name, (ms, mg) in GALS.items():
        Mb = ms + mg
        m200 = m200_from_mstar(ms)
        h = NFW(m200)
        vflat = (G * Mb * A0) ** 0.25
        lines.append(f"\n### {name}: M* = {ms:.1e}, M_gaz froid = {mg:.1e} [P], M_b = {Mb:.1e}; M200 = {m200:.2e}, c = {h.c:.1f}, R200 = {h.r200:.0f} kpc ; V_loi plate (G M_b a0)^1/4 = {vflat:.1f} km/s")
        for D in (1.0, 2.0):
            lines.append(f"\nD = {D}")
            lines.append("| r (kpc) | V loi | V règle sans paroi | V règle paroi 450 | g_c/p* | ΔΣ loi | ΔΣ sans paroi | ΔΣ paroi 450 |")
            lines.append("|---|---|---|---|---|---|---|---|")
            res = {}
            for key, wall, law in [("law", None, True), ("nowall", None, False), ("wall", RWALL, False)]:
                if law:
                    gb = G * Mb / rgrid ** 2
                    g = gb + pstar(gb)
                else:
                    g = g_rule(rgrid, Mb, h, D, wall)
                Meff = rgrid ** 2 * g / G
                res[key] = esd(rgrid, Meff, RS_OUT)
            for i, r in enumerate(RS_OUT):
                r = float(r)
                gb = G * Mb / r ** 2
                vl = np.sqrt(r * (gb + pstar(gb)[0]))
                vn = np.sqrt(r * g_rule(np.array([r]), Mb, h, D)[0])
                vw = np.sqrt(r * g_rule(np.array([r]), Mb, h, D, RWALL)[0])
                q = h.g(r) / D / pstar(gb)[0]
                lines.append(f"| {r:.0f} | {vl:.1f} | {vn:.1f} | {vw:.1f} | {q:.2f} | {res['law'][i]:.2f} | {res['nowall'][i]:.2f} | {res['wall'][i]:.2f} |")
    s = "\n".join(lines)
    print(s)
    open(os.path.join(OUT, "q4_summary.md"), "w").write(s)


if __name__ == "__main__":
    main()
