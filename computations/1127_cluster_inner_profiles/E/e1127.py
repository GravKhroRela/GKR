"""Dossier 1127 (E): inner mass profiles of clusters in v26 (frozen cold charge + BCG).

Units: kpc, Msun. Compares to Newman et al. 2013a,b.
"""
import numpy as np
from scipy.optimize import brentq

H = 0.7; G = 4.30091e-6
Z = 0.25
OM = 0.3
EZ2 = OM * (1 + Z)**3 + 1 - OM
RHO_CRIT = 277.5 * H**2 * EZ2
FB = 0.156
out = []
def say(s=""):
    print(s); out.append(s)

def c200_dm14(M200, z=Z):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z**1.21)
    b = -0.101 + 0.026 * z
    return 10**(a + b * np.log10(M200 * H / 1e12))

def nfw_M(r, M200, c, R200):
    rs = R200 / c; m = lambda x: np.log(1 + x) - x / (1 + x)
    return M200 * m(r / rs) / m(c)

def hern_M(r, Ms, Re):
    a = Re / 1.815
    return Ms * r**2 / (r + a)**2

def contract(r, Mdm_i, Mb_f, Mtot_i, R200, A=0.85, w=0.8, mode="gnedin"):
    """Return final DM mass profile on grid r (adiabatic contraction)."""
    Mdm_f = np.empty_like(r)
    fdm = Mdm_i(R200 * 10) / Mtot_i(R200 * 10)
    for k, rf in enumerate(r):
        if mode == "blumenthal":
            xf = rf
            f = lambda ri: ri * Mtot_i(ri) - rf * (Mb_f(rf) + fdm * Mtot_i(ri))
        else:
            xf = A * R200 * (rf / R200)**w
            def f(ri):
                xi = A * R200 * (ri / R200)**w
                return ri * Mtot_i(xi) - rf * (Mb_f(xf) + fdm * Mtot_i(xi))
        ri = brentq(f, rf * 1e-3 + 1e-6, rf * 1e3)
        xi = ri if mode == "blumenthal" else A * R200 * (ri / R200)**w
        Mdm_f[k] = fdm * Mtot_i(ri)
    return Mdm_f

def slopes(M200, Ms, Re, mode):
    c = c200_dm14(M200)
    R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3)
    r = np.logspace(np.log10(0.5), np.log10(0.2 * R200), 400)
    Mtot_i = lambda x: nfw_M(x, M200, c, R200)           # initial: baryons follow DM
    Mdm_i = lambda x: (1 - FB) * nfw_M(x, M200, c, R200)
    Mb_f = lambda x: hern_M(x, Ms, Re) + 0.0               # BCG only inside 0.2 R200 (ICM neglected)
    if mode == "none":
        Mdm = Mdm_i(r)
    else:
        Mdm = contract(r, Mdm_i, Mb_f, Mtot_i, R200, mode=mode)
    Mt = Mdm + Mb_f(r)
    rho = lambda M: np.gradient(M, r) / (4 * np.pi * r**2)
    rt, rd = rho(Mt), rho(Mdm)
    sel = (r >= 0.003 * R200) & (r <= 0.03 * R200)
    gam_tot = -np.polyfit(np.log(r[sel]), np.log(rt[sel]), 1)[0]
    s2 = (r >= 5) & (r <= 20)
    beta = -np.mean(np.gradient(np.log(rd), np.log(r))[s2])
    beta_fit = -np.polyfit(np.log(r[s2]), np.log(rd[s2]), 1)[0]
    fstar10 = hern_M(10.0, Ms, Re) / (hern_M(10.0, Ms, Re) + np.interp(10.0, r, Mdm))
    return gam_tot, beta, beta_fit, R200, c, fstar10

say(f"z={Z}, h={H}, Dutton-Maccio c200 at z=0.25")
res = {}
for mode in ("none", "gnedin", "blumenthal"):
    say(f"=== contraction: {mode} ===")
    g_all = []; b_all = []
    for M200 in (0.4e15, 1e15, 2e15):
        for Ms in (0.7e12, 1.5e12, 3e12):
            for Re in (20.0, 40.0):
                g, b, bf, R200, c, f10 = slopes(M200, Ms, Re, mode)
                g_all.append(g); b_all.append(b)
                say(f"M200={M200:.1e} (R200={R200:.0f}, c={c:.2f}) M*={Ms:.1e} Re={Re:.0f}: gamma_tot={g:.3f} "
                    f"beta_charge(local mean 5-20 kpc)={b:.3f} (fit {bf:.3f}); M*/M(<10kpc)={f10:.2f}")
    res[mode] = (np.array(g_all), np.array(b_all))
    say(f"  range gamma_tot {min(g_all):.3f}-{max(g_all):.3f} (mean {np.mean(g_all):.3f}); "
        f"beta_charge {min(b_all):.3f}-{max(b_all):.3f} (mean {np.mean(b_all):.3f})")

g, b = res["gnedin"]
dg = abs(np.mean(g) - 1.16); db = abs(np.mean(b) - 0.50)
v = lambda d, a: "OUI" if d <= a else ("PARTIEL" if d <= 2 * a else "NON")
say(f"Verdict on variant (ii): C1 |<gamma>-1.16| = {dg:.3f} -> {v(dg, 0.09)}; C2 |<beta>-0.50| = {db:.3f} -> {v(db, 0.17)}")
open("/home/claude/gkr/dossier_1127/E/out_e1127.txt", "w").write("\n".join(out) + "\n")
