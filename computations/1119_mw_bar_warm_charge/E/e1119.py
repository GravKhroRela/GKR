"""
Dossier 1119 / E -- Milky Way bar with a warm charge.
Baryons: McMillan (2017) components (bulge treated spherically on its homoeoid radius;
discs razor-thin, exponential stellar discs via Freeman, gas discs via Hankel transform).
Law: V'(q) = g_b, g = g_b + q. Charge density (spherical): M_c = q R^2/G.
Isotropic Jeans for a charge feeling full gravity: sigma^2 = (1/rho) int_r^inf rho g dr.
Units: kpc, km/s, Msun.
"""
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.special import i0, i1, k0, k1, j0, j1
from scipy.optimize import brentq

G = 4.30091e-6
a0 = 1.132e-10 * 3.0857e19 / 1e6
pc3 = 1e9   # Msun/pc^3 -> Msun/kpc^3
out = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)


# ---- bulge (McMillan 2017) ----
rho0b, r0b, rcut, alpha, qb = 98.4 * pc3, 0.075, 2.1, 1.8, 0.5
def Mbulge(m):
    f = lambda x: 4 * np.pi * qb * x**2 * rho0b / (1 + x / r0b) ** alpha * np.exp(-(x / rcut) ** 2)
    return quad(f, 0, m, limit=200)[0]


# ---- discs ----
def v2_freeman(R, S0, Rd):
    y = R / (2 * Rd)
    return 4 * np.pi * G * S0 * Rd * y**2 * (i0(y) * k0(y) - i1(y) * k1(y))

def v2_hankel(R, Sig, Rmax=80.0):
    # thin disc: V^2 = 2 pi G R int k J1(kR) S(k) dk, S(k) = int Sigma(R') J0(kR') R' dR'
    Rp = np.linspace(1e-3, Rmax, 4000); Sp = Sig(Rp)
    ks = np.linspace(1e-4, 40, 6000)
    Sk = np.array([np.trapezoid(Sp * j0(k * Rp) * Rp, Rp) for k in ks])
    return np.array([2 * np.pi * G * r * np.trapezoid(ks * j1(ks * r) * Sk, ks) for r in np.atleast_1d(R)])

S_thin, Rd_thin = 895.9e6, 2.5
S_thick, Rd_thick = 183.0e6, 3.02
HI = lambda R: 53.1e6 * np.exp(-4.0 / R - R / 7.0)
H2 = lambda R: 2179.5e6 * np.exp(-12.0 / R - R / 1.5)


def vbar2(R, fdisc=1.0):
    R = np.atleast_1d(R)
    vb = np.array([G * Mbulge(r) / r for r in R])
    vd = fdisc * (v2_freeman(R, S_thin, Rd_thin) + v2_freeman(R, S_thick, Rd_thick))
    vg = v2_hankel(R, HI) + v2_hankel(R, H2)
    return vb + vd + vg, vb, vd, vg


def Vp(p):
    return 2 * p * ((1 - p / a0) ** -0.5 - 1)

def law_q(g):
    return brentq(lambda p: Vp(p) - g, 0, a0 * (1 - 1e-14)) if g > 0 else 0.0


def nfw_rho(r):
    rs, rhos = 19.6, 0.00854 * pc3
    x = r / rs
    return rhos / (x * (1 + x) ** 2)


def run(fdisc=1.0, tag=""):
    R = np.geomspace(0.05, 300, 500)
    vb2, vbb, vdd, vgg = vbar2(R, fdisc)
    gb = np.clip(vb2, 0, None) / R
    q = np.array([law_q(g) for g in gb])
    Vt2 = vb2 + q * R
    Mc = q * R**2 / G
    rho = np.gradient(Mc, R) / (4 * np.pi * R**2)
    g = Vt2 / R
    # Jeans with tail: beyond 300 kpc, rho ~ r^-2, g = V^2/r -> int = rho V^2/2
    integrand = rho * g
    I = cumulative_trapezoid(integrand[::-1], -R[::-1], initial=0)[::-1]
    I = I + rho[-1] * Vt2[-1] / 2.0 * (R[-1] / R) ** 0   # tail constant
    I = I - 0  # (tail added uniformly: int_{300}^inf rho g)
    s2 = I / rho
    P(f"\n=== McMillan baryons, disc x{fdisc} {tag} ===")
    for Rq in (8.122,):
        i = np.argmin(abs(R - Rq))
        P(f"  V_tot(R0)={np.sqrt(Vt2[i]):.1f} km/s, V_bar={np.sqrt(vb2[i]):.1f}  (Eilers+2019: ~229)")
    P("   R     Vbar   Vtot   rho_c(Msun/pc3)  rho_NFW  ratio   sigma  sigma/Vtot")
    for Rq in (0.3, 0.5, 1.1, 1.6, 2.5, 4.3, 5.1, 6.6, 8.1, 12, 20, 50, 100):
        i = np.argmin(abs(R - Rq))
        P(f"  {R[i]:5.2f} {np.sqrt(vb2[i]):6.1f} {np.sqrt(Vt2[i]):6.1f}  {rho[i]/pc3:10.4g}   {nfw_rho(R[i])/pc3:8.4g} {rho[i]/nfw_rho(R[i]):6.2f}  "
          f"{np.sqrt(max(s2[i],0)):6.1f}  {np.sqrt(max(s2[i],0)/Vt2[i]):.2f}")
    neg = np.any(s2 <= 0) or np.any(rho <= 0)
    P(f"  any rho<=0 or sigma^2<=0: {neg}; min rho={rho.min()/pc3:.3g}")
    i1k, i50 = np.argmin(abs(R - 1)), np.argmin(abs(R - 50))
    P(f"  sigma(1 kpc)/sigma(50 kpc) = {np.sqrt(s2[i1k]/s2[i50]):.2f}")
    # isothermal comparison: with sigma const = sigma(6.6), rho_iso/rho at 1 and 0.5 kpc (normalised at 6.6)
    i66 = np.argmin(abs(R - 6.6))
    Phi = -cumulative_trapezoid(g[::-1], R[::-1], initial=0)[::-1]   # Phi(r) - Phi(300)
    for sref in (s2[i66],):
        for Rq in (0.5, 1.0, 2.0, 20, 100):
            i = np.argmin(abs(R - Rq))
            ratio = np.exp(-(Phi[i] - Phi[i66]) / sref) / (rho[i] / rho[i66])
            P(f"  isothermal at sigma(6.6)={np.sqrt(sref):.0f}: rho_iso/rho_law at {Rq} kpc = {ratio:.3g}")
    return R, rho, s2, Vt2


for f in (1.0, 0.8, 1.2):
    run(f)
open("/home/claude/gkr/dossier_1119/E/out_e1119.txt", "w").write("\n".join(out) + "\n")
