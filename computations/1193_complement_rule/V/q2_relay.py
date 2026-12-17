"""Q2: where does the charge take over (g_c > p_star)? Halos 1e10..1e15 Msun. V_1193."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import G, A0, pstar, mstar_moster, NFW

OUT = os.path.dirname(os.path.abspath(__file__))
FB = 0.049 / 0.31  # cosmic baryon fraction 0.158


def f500_fid(m500):
    """[P] fiducial hot-gas fraction inside R500 (gas mass / M500), order of magnitude of X-ray
    scalings (clusters ~0.10-0.13, groups ~0.05-0.08); extrapolated, very uncertain below 1e13."""
    return np.minimum(0.13, 0.125 * (m500 / 1e15) ** 0.15)


class Halo:
    def __init__(self, m200, f500_scale=1.0, f500_abs=None, re_frac=0.015, rc_frac=0.1):
        self.h = NFW(m200)
        self.ms = mstar_moster(m200)
        self.r500 = self.h.r_mean_density(500.0)
        self.m500 = self.h.mass(self.r500)
        f = f500_abs if f500_abs is not None else f500_scale * f500_fid(self.m500)
        f = min(f, FB - self.ms / self.m500) if f > 0 else 0.0
        self.f500 = max(f, 0.0)
        self.a_h = re_frac * self.h.r200 / 1.815        # Hernquist scale [P]
        self.rc = rc_frac * self.r500                     # beta-model core, beta=2/3 [P]
        mg_shape = lambda r: r - self.rc * np.arctan(r / self.rc)
        self.mg_norm = self.f500 * self.m500 / mg_shape(self.r500)
        self._mgs = mg_shape

    def mgas(self, r):
        return self.mg_norm * self._mgs(np.asarray(r, float))

    def mstar(self, r):
        r = np.asarray(r, float)
        return self.ms * r ** 2 / (r + self.a_h) ** 2

    def gb(self, r):
        r = np.asarray(r, float)
        return G * (self.mstar(r) + self.mgas(r)) / r ** 2

    def summary(self, D=1.0):
        r = self.r500
        gb = self.gb(r)
        p = pstar(gb)[0]
        gc = self.h.g(r) / D
        mc = self.h.mass(r) / D
        mlaw = r ** 2 * p / G
        mg = self.mgas(r)
        excess = max(0.0, mc - mlaw) / mg if mg > 0 else np.nan
        # crossings g_c/D = p_star on log grid 1e-3 R200 .. 3 R200
        rr = np.logspace(np.log10(1e-3 * self.h.r200), np.log10(3 * self.h.r200), 3000)
        s = self.h.g(rr) / D - pstar(self.gb(rr))
        idx = np.where(np.diff(np.sign(s)) != 0)[0]
        cross = [float(np.sqrt(rr[i] * rr[i + 1])) for i in idx]
        return dict(r500=r, m500=self.m500, gb_a0=gb / A0, p_a0=p / A0, gc_a0=gc / A0,
                    ratio=mc / mlaw, excess_over_gas=excess, mgas=mg, cross=cross,
                    sign_in=np.sign(s[0]), sign_out=np.sign(s[-1]), ms=self.ms)


def fmt_cross(d, h):
    """describe where g_c > p_star."""
    c = d["cross"]
    if not c:
        return "partout" if d["sign_in"] > 0 else "nulle part"
    segs = []
    sign = d["sign_in"]
    edges = [None] + c + [None]
    for a, b in zip(edges[:-1], edges[1:]):
        if sign > 0:
            segs.append(f"[{'0' if a is None else f'{a:.0f}'}–{'∞' if b is None else f'{b:.0f}'}]")
        sign = -sign
    return " ∪ ".join(segs) + " kpc"


def main():
    masses = 10 ** np.arange(10, 15.01, 0.5)
    lines = []
    for label, kw in [("sans gaz chaud", dict(f500_abs=0.0)),
                      ("gaz bas (0,5×fid)", dict(f500_scale=0.5)),
                      ("gaz fiduciel", dict(f500_scale=1.0)),
                      ("gaz haut (1,5×fid, ≤ f_b−f*)", dict(f500_scale=1.5)),
                      ("fermeture (f_b − f*)", dict(f500_abs=1.0))]:
        for D in (1.0, 2.0):
            lines.append(f"\n### {label}, D = {D}\n")
            lines.append("| log M200 | log M* | f_gas,500 | R500 kpc | g_b/a0 | p*/a0 | g_c/a0 | M_charge/M_loi (R500) | excès/M_gaz | zone g_c>p* |")
            lines.append("|---|---|---|---|---|---|---|---|---|---|")
            for m in masses:
                H = Halo(m, **kw)
                d = H.summary(D)
                lines.append(f"| {np.log10(m):.1f} | {np.log10(H.ms):.2f} | {H.f500:.3f} | {d['r500']:.0f} | {d['gb_a0']:.4f} | {d['p_a0']:.4f} | {d['gc_a0']:.4f} | {d['ratio']:.2f} | {d['excess_over_gas']:.2f} | {fmt_cross(d, H)} |")
    s = "\n".join(lines)
    print(s)
    open(os.path.join(OUT, "q2_summary.md"), "w").write(s)


if __name__ == "__main__":
    main()
