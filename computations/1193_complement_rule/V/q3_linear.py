"""Q3: would the law's supplement act on linear perturbations without walls?
Linear theory, Om=0.31, Ob=0.049, H0=67.7. Spherical top-hat estimate: peculiar g = (Om_i/2) H0^2 (1+z)^2 delta_i r_com.
sigma(R) from Eisenstein & Hu 1998 no-wiggle transfer function, ns=0.965, sigma8=0.81 [P]."""
import os, sys
import numpy as np
from scipy.integrate import quad
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import A0, pstar

OM, OB, H0 = 0.31, 0.049, 67.7
OC = OM - OB
h = H0 / 100
H0k = H0 / 1000.0                 # km/s/kpc
NS, S8 = 0.965, 0.81


def T_eh(k):  # k in 1/Mpc
    th = 2.7255 / 2.7
    om = OM * h * h
    fb = OB / OM
    s = 44.5 * np.log(9.83 / om) / np.sqrt(1 + 10 * (OB * h * h) ** 0.75)
    ag = 1 - 0.328 * np.log(431 * om) * fb + 0.38 * np.log(22.3 * om) * fb ** 2
    gam = OM * h * (ag + (1 - ag) / (1 + (0.43 * k * s) ** 4))
    q = k * th ** 2 / (gam * h)
    L0 = np.log(2 * np.e + 1.8 * q)
    C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)


def sigma_raw(R):  # R Mpc (comoving), top-hat
    def integrand(lk):
        k = np.exp(lk)
        x = k * R
        W = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
        return k ** 3 * k ** NS * T_eh(k) ** 2 * W ** 2 / (2 * np.pi ** 2)
    return np.sqrt(quad(integrand, np.log(1e-5), np.log(1e3), limit=500)[0])


NORM = S8 / sigma_raw(8 / h)
sigma = lambda R: NORM * sigma_raw(R)


def growth(z):
    """linear growth D(z)/D(0) for flat LCDM (matter+Lambda; radiation neglected) via integral."""
    OL = 1 - OM
    def Dun(a):
        E = lambda aa: np.sqrt(OM / aa ** 3 + OL)
        I = quad(lambda aa: 1 / (aa * E(aa)) ** 3, 0, a)[0]
        return 2.5 * OM * E(a) * I
    return Dun(1 / (1 + z)) / Dun(1.0)


def fields(z, delta_c, delta_b, rcom_kpc):
    gb = OB / 2 * H0k ** 2 * (1 + z) ** 2 * delta_b * rcom_kpc
    gc = OC / 2 * H0k ** 2 * (1 + z) ** 2 * delta_c * rcom_kpc
    return gb, pstar(gb)[0], gc


def main():
    out = []
    Lstar = 2 * A0 * OB / (OC ** 2 * H0k ** 2)
    out.append(f"Deep-regime crossover today (delta_b=delta_c=delta): p*>g_c iff delta*r_com < L* = 2 a0 Ob/(Oc^2 H0^2) = {Lstar/1000:.0f} Mpc")
    out.append(f"sigma8 check: sigma(8/h)={sigma(8/h):.3f}")
    out.append("\nToday (z=0), delta = sigma_lin(R) and delta = 1:")
    out.append("| R com (Mpc) | sigma_lin | g_b/a0 (δ=σ) | p*/a0 | g_c/a0 | p*/g_c | p*/g_c (δ=1) |")
    out.append("|---|---|---|---|---|---|---|")
    for R in [0.5, 1, 2, 5, 10, 20, 50, 100]:
        s = sigma(R)
        gb, p, gc = fields(0, s, s, R * 1000)
        gb1, p1, gc1 = fields(0, 1, 1, R * 1000)
        out.append(f"| {R} | {s:.3f} | {gb/A0:.2e} | {p/A0:.2e} | {gc/A0:.2e} | {p/gc:.1f} | {p1/gc1:.1f} |")
    zr = 1100
    Dg = growth(zr)
    out.append(f"\nRecombination z={zr}: growth D(z)/D(0) = {Dg:.2e} (matter+Lambda, radiation neglected: [P], overestimates delta_c slightly)")
    out.append("delta_c = sigma_lin(R) * D ; delta_b = r_b * delta_c with r_b in {0.01, 0.1, 1} [P]")
    out.append("| R com (Mpc) | δ_c | g_c/a0 | p*/g_c (r_b=0.01) | (0.1) | (1) |")
    out.append("|---|---|---|---|---|---|")
    for R in [0.1, 0.5, 1, 5, 10, 50, 100]:
        dc = sigma(R) * Dg
        row = []
        for rb in (0.01, 0.1, 1.0):
            gb, p, gc = fields(zr, dc, rb * dc, R * 1000)
            row.append(p / gc)
        out.append(f"| {R} | {dc:.2e} | {gc/A0:.2e} | {row[0]:.2f} | {row[1]:.2f} | {row[2]:.2f} |")
    # redshift at which p* = g_c for given R (delta_b=delta_c, linear growth)
    out.append("\nRedshift z_x below which p* > g_c (δ_b = δ_c = σ(R) D(z)) :")
    from scipy.optimize import brentq
    for R in [1, 10, 100]:
        f = lambda lz: np.log(fields(10 ** lz - 1, sigma(R) * growth(10 ** lz - 1), sigma(R) * growth(10 ** lz - 1), R * 1000)[1] /
                              fields(10 ** lz - 1, sigma(R) * growth(10 ** lz - 1), sigma(R) * growth(10 ** lz - 1), R * 1000)[2])
        try:
            lz = brentq(f, 0.0, np.log10(3000))
            out.append(f"  R={R} Mpc: z_x = {10**lz-1:.0f}")
        except ValueError:
            out.append(f"  R={R} Mpc: no crossing in 0<z<3000 (sign at z=0: {np.sign(f(0.0))})")
    s = "\n".join(out)
    print(s)
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "q3_summary.md"), "w").write(s)


if __name__ == "__main__":
    main()
