import numpy as np
from scipy.optimize import brentq
from halos import *

masses = [1e11, 3e11, 1e12, 2e12, 3e12, 5e12, 1e13, 2e13, 3e13, 1e14, 3e14, 1e15]


def table(charge, sign=+1, label=""):
    print(f"\n===== charge = {charge}  (selection sign {sign:+d}) {label} =====")
    print(f"{'M200':>8} {'M500':>8} {'c':>5} {'R500':>6} {'R200':>6} {'M*':>8} {'fg500':>5} | "
          f"{'h/p .1R5':>8} {'h/p R500':>8} {'h/p R200':>8} | {'r_coex/R200':>10} | "
          f"{'Mp/Ml R500':>10} {'Mp/Ml R200':>10} {'Mp/Ml 15Re':>10} | h<p intervals (units R500)")
    for M in masses:
        H = Halo(M, charge)
        rr = np.array([0.1 * H.R500, H.R500, H.R200])
        b, h, p = H.fields(rr)
        Re = 1.8153 * H.a_h
        rat, op, *_ = H.ratio_pred_law(np.array([H.R500, H.R200, 15 * Re]), sign)
        rg = np.logspace(np.log10(1e-3 * H.R500), np.log10(3 * H.R200), 3000)
        bg, hg, pg = H.fields(rg)
        opg, *_ = H.selection(rg, sign)
        iv = intervals(hg < pg, rg)
        ivo = intervals(opg & (hg < pg), rg)
        s = "; ".join(f"{a/H.R500:.3g}-{c/H.R500:.3g}" for a, c in iv) or "none"
        so = "; ".join(f"{a/H.R500:.3g}-{c/H.R500:.3g}" for a, c in ivo) or "none"
        print(f"{M:8.1e} {H.M500:8.2e} {H.c:5.2f} {H.R500:6.0f} {H.R200:6.0f} {H.Mstar:8.2e} {H.fgas500:5.3f} | "
              f"{h[0]/p[0]:8.3f} {h[1]/p[1]:8.3f} {h[2]/p[2]:8.3f} | {H.r_coex()/H.R200:10.2f} | "
              f"{rat[0]:10.3f} {rat[1]:10.3f} {rat[2]:10.3f} | h<p: {s} | open&h<p: {so}")


def crossing(charge, where="R500"):
    def f(lm):
        H = Halo(10**lm, charge)
        r = H.R500 if where == "R500" else H.R200 if where == "R200" else 0.1 * H.R500
        b, h, p = H.fields(np.array([r]))
        return h[0] / p[0] - 1
    lms = np.linspace(11, 15, 401)
    vals = np.array([f(l) for l in lms])
    roots = []
    for i in range(len(lms) - 1):
        if np.sign(vals[i]) != np.sign(vals[i + 1]):
            l = brentq(f, lms[i], lms[i + 1], xtol=1e-6)
            H = Halo(10**l, charge)
            roots.append((10**l, H.M500, "up" if vals[i + 1] > vals[i] else "down"))
    return roots, lms, vals


if __name__ == "__main__":
    print(f"rho_coex = {RHO_COEX:.1f} Msun/kpc^3; a0^2/4piG = {ENERGY_UNIT:.4e} Msun (km/s)^2/kpc^3; "
          f"rho_coex sigma*^2 = {RHO_COEX*SIGMA_STAR**2:.3e}; ratio = {RHO_COEX*SIGMA_STAR**2/ENERGY_UNIT:.3e} (a0^2/4piG)")
    for ch in ["inherited", "full"]:
        table(ch, +1)
        for where in ["0.1R500", "R500", "R200"]:
            roots, lms, vals = crossing(ch, where)
            print(f"  h/p = 1 at {where}: " + ("; ".join(f"M200={a:.3e} M500={m:.3e} ({d})" for a, m, d in roots) or "no crossing in 1e11-1e15"))
    # variant (not protocol): opposite sign of the density term
    table("inherited", -1, label="[VARIANT, not protocol: density term with reversed sign]")
    # detail around the bascule
    print("\nDetail h/p at R500 (inherited) around the crossing and gas threshold:")
    for lm in np.arange(12.0, 13.81, 0.1):
        H = Halo(10**lm, "inherited")
        b, h, p = H.fields(np.array([H.R500]))
        print(f"  M200={10**lm:.2e} M500={H.M500:.2e} gas={H.has_gas} b={b[0]:.4f} h={h[0]:.4f} p={p[0]:.4f} h/p={h[0]/p[0]:.3f}")
    print("\nSame, without gas at all (stars only):")
    for lm in np.arange(12.0, 13.81, 0.2):
        H = Halo(10**lm, "inherited", gas=False)
        b, h, p = H.fields(np.array([H.R500]))
        print(f"  M200={10**lm:.2e} M500={H.M500:.2e} h/p={h[0]/p[0]:.3f}")
