"""Dossier 1136, verifier V: T3 (degeneracy of the law's phantom density on SPARC
and at large lensing radii), T4 (cluster cores), C3 / C4.

Law: V'(q) = g_b, V'(p) = 2p[(1-p/a0)^(-1/2) - 1]; parametrised q = a0 t(2-t),
g_b = 2 a0 t^2 (2-t)/(1-t).  Spherical phantom density
rho_ph = (1/(4 pi G r^2)) d(r^2 q)/dr = q/(4 pi G r) * (2 + dlnq/dlnr).
Degeneracy D = rho lambda_T^3 / m, lambda_T = h/(m sigma sqrt(2 pi)); D ∝ m^-4 at fixed sigma.
"""
import os
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
SPARC = "/home/claude/depot_gkr/data/sparc"
G = 4.30091e-6          # kpc (km/s)^2 / Msun
A0 = 3493.0             # (km/s)^2 / kpc
ZETA = 2.612
H = 6.62607015e-34
EV = 1.78266192e-36     # kg per eV/c^2
MSUN_KPC3 = 1.98892e30 / (3.0856776e19) ** 3   # kg/m^3 per Msun/kpc^3
UD, UB = 0.5, 0.7
MASSES = [1.8, 10.0, 30.0, 100.0, 300.0]

out_lines = []


def say(s=""):
    print(s)
    out_lines.append(s)


def degeneracy(rho, sigma_kms, m_ev):
    """rho in Msun/kpc^3, sigma in km/s."""
    m = m_ev * EV
    lam = H / (m * sigma_kms * 1e3 * np.sqrt(2 * np.pi))
    return rho * MSUN_KPC3 / m * lam ** 3


def m_crit(rho, sigma_kms):
    """Mass (eV) at which D = 2.612 (D ∝ m^-4)."""
    d1 = degeneracy(rho, sigma_kms, 1.0)
    return (d1 / ZETA) ** 0.25


def q_of_gb(gb):
    """Solve V'(q) = g_b via t in (0,1)."""
    gb = np.atleast_1d(gb).astype(float)
    q = np.zeros_like(gb)
    for i, g in enumerate(gb):
        if g <= 0:
            q[i] = 0.0
            continue
        f = lambda t: 2 * A0 * t * t * (2 - t) / (1 - t) - g
        t = brentq(f, 1e-14, 1 - 1e-15, xtol=1e-16, rtol=1e-14)
        q[i] = A0 * t * (2 - t)
    return q


def read_table():
    tab = {}
    with open(os.path.join(SPARC, "SPARC_Lelli2016c.mrt")) as fh:
        lines = fh.readlines()
    for ln in lines[98:]:
        f = ln.split()
        if len(f) < 18 or ln.startswith("-"):
            continue
        name = f[0]
        inc = float(f[5])
        vflat = float(f[15])
        qual = int(f[17])
        tab[name] = dict(inc=inc, vflat=vflat, Q=qual)
    return tab


def load(name):
    d = np.loadtxt(os.path.join(SPARC, "rotmod", name + "_rotmod.dat"))
    return d


def main():
    tab = read_table()
    # sanity on the law
    say("Law check: q(g_b) at g_b/a0 = 1e-3,1,100 -> q/a0 = " +
        ", ".join("%.4g" % (q_of_gb(x * A0)[0] / A0) for x in [1e-3, 1, 100]))
    say("  deep limit sqrt(gb/a0) at 1e-3: %.4g" % np.sqrt(1e-3))
    rows = []
    gb_max = 0.0
    neg_gb = 0
    for name, info in sorted(tab.items()):
        if info["Q"] > 2 or info["inc"] < 30:
            continue
        d = load(name)
        r, vobs = d[:, 0], d[:, 1]
        vg, vd, vb = d[:, 3], d[:, 4], d[:, 5]
        v2b = vg * np.abs(vg) + UD * vd * np.abs(vd) + UB * vb * np.abs(vb)
        gb = v2b / r
        neg_gb += int(np.sum(gb <= 0))
        gb_max = max(gb_max, gb.max())
        q = q_of_gb(gb)
        ok = q > 0
        lnq = np.full_like(q, np.nan)
        lnq[ok] = np.log(q[ok])
        if len(r) >= 2:
            s = np.gradient(lnq, np.log(r))
        else:
            s = np.full_like(r, -1.0)
        rho = q / (4 * np.pi * G * r) * (2 + s)
        rho_flat = q / (4 * np.pi * G * r)          # variant: slope -1
        vflat = info["vflat"] if info["vflat"] > 0 else np.nanmax(vobs[-3:])
        for i in range(len(r)):
            rows.append((name, r[i], vobs[i], gb[i], q[i], s[i], rho[i],
                         rho_flat[i], vflat, int(vb.max() > 0)))
    names = np.array([x[0] for x in rows])
    R = np.array([x[1:] for x in rows], dtype=float)
    r, vobs, gb, q, s, rho, rhof, vflat, hasb = R.T
    n = len(r)
    say("\nSPARC sample: Q<=2, inc>=30: %d galaxies, %d points" %
        (len(set(names)), n))
    say("g_b <= 0 points (q set 0): %d; max g_b/a0 = %.1f" % (neg_gb, gb_max / A0))
    say("max support per unit mass needed g = g_b + q: %.1f a0 (q <= a0 always; max q/a0 = %.4f)"
        % ((gb + q).max() / A0, q.max() / A0))
    frac_gb_gt_a0 = np.mean(gb > A0)
    say("fraction of points with g_b > a0: %.3f ; g_b > 10 a0: %.4f" %
        (frac_gb_gt_a0, np.mean(gb > 10 * A0)))
    bad_rho = ~(rho > 0) | ~np.isfinite(rho)
    say("points with rho_ph <= 0 or undefined (spherical estimate): %d (%.3f)" %
        (bad_rho.sum(), bad_rho.mean()))

    say("\nT3 table: fraction of points where the law CANNOT be carried (D_ph < 2.612)")
    say("  A = rho_ph<=0 counted as failure; B = excluded; F = rho with slope -1 (flat)")
    for lab, sig in [("sigma=Vobs/sqrt2", vobs / np.sqrt(2)), ("sigma=Vobs/2", vobs / 2)]:
        sig = np.where(sig > 0, sig, np.nan)
        mc = np.where(rho > 0, m_crit(np.where(rho > 0, rho, 1.0), sig), 0.0)
        mcf = m_crit(rhof, sig)
        valid = np.isfinite(sig) & (rho > 0)
        say("  %s" % lab)
        say("    m[eV]   fail_A   fail_B   fail_F")
        for m in MASSES:
            fa = np.mean(~(np.nan_to_num(mc) >= m) | bad_rho)
            fb = np.mean(mc[valid] < m)
            ff = np.nanmean(mcf < m)
            say("    %6.1f  %7.4f  %7.4f  %7.4f" % (m, fa, fb, ff))
        # m at which 95% of points still degenerate
        say("    m_95 (95%% of points carried): A %.2f  B %.2f  F %.2f eV" %
            (np.nanpercentile(np.where(bad_rho, 0, mc), 5),
             np.percentile(mc[valid], 5), np.nanpercentile(mcf, 5)))
        say("    median per-point m_crit (B): %.1f eV; 5/50/95 pct: %s" %
            (np.median(mc[valid]),
             np.round(np.percentile(mc[valid], [5, 50, 95]), 1)))
        if lab.startswith("sigma=Vobs/sqrt2"):
            mc_ref = mc.copy()

    # per-galaxy: outermost point and innermost point m_crit (reference sigma)
    say("\nPer galaxy (sigma = Vobs/sqrt2): m_crit at outermost and innermost valid point")
    gal_out, gal_in, gal_v = [], [], []
    for g in sorted(set(names)):
        sel = (names == g) & (rho > 0) & (vobs > 0)
        if sel.sum() == 0:
            continue
        idx = np.where(sel)[0]
        gal_out.append(mc_ref[idx[-1]])
        gal_in.append(mc_ref[idx[0]])
        gal_v.append(vflat[idx[0]])
    gal_out, gal_in, gal_v = map(np.array, (gal_out, gal_in, gal_v))
    say("  outermost: 5/50/95 pct m_crit = %s eV" % np.round(np.percentile(gal_out, [5, 50, 95]), 1))
    say("  innermost: 5/50/95 pct m_crit = %s eV" % np.round(np.percentile(gal_in, [5, 50, 95]), 1))
    dw = gal_v < 80
    say("  dwarfs (Vflat<80, n=%d) innermost m_crit: min/median/max = %.0f / %.0f / %.0f eV"
        % (dw.sum(), gal_in[dw].min(), np.median(gal_in[dw]), gal_in[dw].max()))

    # large radii analytic
    say("\nT3 large radii: rho_ph = sqrt(G M a0)/(4 pi G r^2), sigma^2 = Vf^2/2, Vf^4 = G M a0")
    say("   M_b      Vf     r[kpc]  rho[Msun/kpc3]   m_crit[eV]   D(1.8)   D(10)")
    mmax_lens = {}
    for M in [1e9, 1e10, 1e11]:
        vf = (G * M * A0) ** 0.25
        for rr in [100.0, 300.0]:
            rh = vf ** 2 / (4 * np.pi * G * rr ** 2)
            sg = vf / np.sqrt(2)
            mcr = m_crit(rh, sg)
            mmax_lens[(M, rr)] = mcr
            say("  %.0e  %6.1f  %6.0f   %10.4g      %7.2f    %8.3g  %8.3g" %
                (M, vf, rr, rh, mcr, degeneracy(rh, sg, 1.8), degeneracy(rh, sg, 10.0)))
    # also with sigma = Vf/2 variant
    say("  variant sigma = Vf/2: m_crit at 300 kpc = " + ", ".join(
        "%.2f (M=%.0e)" % (m_crit((G * M * A0) ** 0.5 / (4 * np.pi * G * 300 ** 2),
                                   (G * M * A0) ** 0.25 / 2), M) for M in [1e9, 1e10, 1e11]))
    # actual law (not deep) at 300 kpc for check: g_b = GM/r^2
    say("  check with exact law at 300 kpc (point mass):")
    for M in [1e10, 1e11]:
        rr = np.geomspace(250, 350, 201)
        qq = q_of_gb(G * M / rr ** 2)
        rh = np.gradient(qq * rr ** 2, rr) / (4 * np.pi * G * rr ** 2)
        vf = (G * M * A0) ** 0.25
        say("    M=%.0e: rho(300)=%.4g (deep %.4g)" % (M, rh[100], vf ** 2 / (4 * np.pi * G * 300 ** 2)))

    # C3
    m95 = np.percentile(mc_ref[(rho > 0) & (vobs > 0)], 5)
    m95A = np.nanpercentile(np.where(bad_rho, 0, mc_ref), 5)
    mlens = min(mmax_lens[(1e10, 300.0)], mmax_lens[(1e11, 300.0)])
    say("\nC3: m_95(SPARC, ref sigma) = %.2f eV (B) / %.2f eV (A); m_lens(300 kpc, M>=1e10) = %.2f eV"
        % (m95, m95A, mlens))
    say("    m_max = min = %.2f eV (B) / %.2f (A)" % (min(m95, mlens), min(m95A, mlens)))

    # T4 cluster cores
    say("\nT4 cluster cores: m at which core charge is non-degenerate (D < 2.612)")
    say("   rho_core[Msun/kpc3]  sigma[km/s]  m_crit[eV]")
    for rh in [3e7, 3e8, 3e9]:
        for sg in [300, 500, 800, 1000]:
            say("   %8.1e            %5d       %6.1f" % (rh, sg, m_crit(rh, sg)))
    # area-law check: core of radius rc with total density rho: q = 4 pi G rho rc / 3
    say("  own field of a uniform core q/a0 = 4piG rho r_c/(3 a0) (all quanta, normal included):")
    for rh in [3e7, 3e8]:
        for rc in [10, 20]:
            say("   rho=%.0e r_c=%d kpc: q/a0 = %.2f" % (rh, rc, 4 * np.pi * G * rh * rc / 3 / A0))

    with open(os.path.join(HERE, "out_v1136_t3.txt"), "w") as fh:
        fh.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
