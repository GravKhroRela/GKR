"""Dossier 1128 (E): polarised domain of the central galaxy (BCG) in a non-polarisable cluster.

Readings R1 (passing cluster charge not owned) and R2 (all charge in the domain owned, cooled to the law).
Units kpc, km/s, Msun.
"""
import numpy as np
from scipy.optimize import least_squares

H = 0.7; G = 4.30091e-6; A0 = 3493.0; SIG = 248.0; Z = 0.25; OM = 0.3
RHO_CRIT = 277.5 * H**2 * (OM * (1 + Z)**3 + 1 - OM)
RHO_C_MEAN = 0.26 * 277.5 * H**2 * (1 + Z)**3
PEN = 12.6 * RHO_C_MEAN * SIG**2
FB = 0.156
out = []
def say(s=""):
    print(s); out.append(s)

def U1(p):
    s = np.sqrt(np.clip(1 - p / A0, 0, 1))
    return np.where(p >= A0, np.inf, p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5))

def psi(gb):
    gb = np.asarray(gb, float); lo = np.zeros_like(gb); hi = np.full_like(gb, A0 * (1 - 1e-13))
    for _ in range(90):
        mid = 0.5 * (lo + hi); f = 2 * mid * ((1 - mid / A0)**-0.5 - 1) - gb
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return 0.5 * (lo + hi)

def c200(M):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * Z**1.21); b = -0.101 + 0.026 * Z
    return 10**(a + b * np.log10(M * H / 1e12))

r = np.logspace(np.log10(0.3), np.log10(3000), 3000)

def model(M200, Ms, Re, reading, deplete=False):
    c = c200(M200); R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3); rs = R200 / c
    m = lambda x: np.log(1 + x) - x / (1 + x)
    rho_nfw = (1 - FB) * M200 / (4 * np.pi * rs**3 * m(c)) / ((r / rs) * (1 + r / rs)**2)
    # gas beta model, f_gas(R500)=0.12 ; R500 ~ 0.65 R200
    R500 = 0.65 * R200; rcg = 0.1 * R500
    shape = (1 + (r / rcg)**2)**-1.0
    Mg_un = np.cumsum(4 * np.pi * r**2 * shape * np.gradient(r))
    M500tot = M200 * m(c * 0.65) / m(c)
    Mgas = Mg_un * 0.12 * M500tot / np.interp(R500, r, Mg_un)
    a = Re / 1.815
    Mbcg = Ms * r**2 / (r + a)**2
    gb = G * (Mbcg + Mgas) / r**2
    q = psi(gb)
    Mph = q * r**2 / G
    rho_ph = np.gradient(Mph, r) / (4 * np.pi * r**2)
    Delta = U1(q) / (4 * np.pi * G) - rho_ph * SIG**2 + PEN
    pos = np.where(Delta > 0)[0]
    rd = r[pos[0]] if len(pos) else np.nan
    if reading == "R2":
        rho_c = np.where(r < rd, rho_ph, rho_nfw)
        if deplete:
            rho_c = np.where(r < rd, rho_ph, rho_nfw * np.sqrt(np.clip(1 - (rd / r)**2, 1e-6, 1)))
    else:  # R1: phantom of the BCG domain added on top of the frozen cusp
        rho_c = rho_nfw + np.where(r < rd, rho_ph, 0.0)
    Mc = np.cumsum(4 * np.pi * r**2 * rho_c * np.gradient(r))
    rho_b = np.gradient(Mbcg + Mgas, r) / (4 * np.pi * r**2)
    rho_t = rho_c + rho_b
    sel = (r >= 0.003 * R200) & (r <= 0.03 * R200)
    gam = -np.polyfit(np.log(r[sel]), np.log(rho_t[sel]), 1)[0]
    fs = (r >= 3) & (r <= 100)
    x = r[fs]; y = np.log(rho_c[fs])
    gnfw = lambda p: p[0] - p[1] * np.log(x / rs) - (3 - p[1]) * np.log(1 + x / rs) - y
    pb = least_squares(gnfw, [np.log(rho_nfw[fs][0]), 1.0], bounds=([-np.inf, 0], [np.inf, 2.5])).x
    cnfw = lambda p: p[0] - np.log(10**p[1] + x) - 2 * np.log(rs + x) - y
    pc = least_squares(cnfw, [np.log(rho_nfw[fs][0] * x[0] * rs**2), 1.0], bounds=([-np.inf, -2], [np.inf, 3])).x
    qmax_dom = q[r < rd].max() / A0 if np.isfinite(rd) else np.nan
    mass_ratio = np.interp(rd, r, Mph) / np.interp(rd, r, np.cumsum(4 * np.pi * r**2 * rho_nfw * np.gradient(r))) if np.isfinite(rd) else np.nan
    return dict(rd=rd, gam=gam, beta=pb[1], logrc=pc[1], qmax=qmax_dom, mratio=mass_ratio, R200=R200)

say(f"Analytic area-law estimate r_d = (12/13) sigma*^2/a0 = {12/13*SIG**2/A0:.1f} kpc")
for reading, dep in (("R2", False), ("R2", True), ("R1", False)):
    say(f"=== reading {reading}{' (orbit depletion outside)' if dep else ''} ===")
    acc = []
    for M200 in (0.4e15, 1e15, 2e15):
        for Ms in (0.7e12, 1.5e12, 3e12):
            for Re in (20.0, 40.0):
                d = model(M200, Ms, Re, reading, dep)
                acc.append(d)
                say(f"M200={M200:.1e} M*={Ms:.1e} Re={Re:.0f}: r_d={d['rd']:.1f} kpc (q_max/a0 in domain {d['qmax']:.3f}; "
                    f"M_phantom/M_frozen at r_d {d['mratio']:.2f}) gamma_tot={d['gam']:.3f} beta_gNFW={d['beta']:.3f} log r_core={d['logrc']:.2f}")
    g = np.array([d["gam"] for d in acc]); b = np.array([d["beta"] for d in acc]); lc = np.array([d["logrc"] for d in acc])
    rd = np.array([d["rd"] for d in acc])
    v = lambda dd, t: "OUI" if dd <= t else ("PARTIEL" if dd <= 2 * t else "NON")
    say(f"  r_d {np.nanmin(rd):.1f}-{np.nanmax(rd):.1f} kpc; <gamma>={g.mean():.3f} ({g.min():.2f}-{g.max():.2f}) -> C4 {v(abs(g.mean()-1.16),0.09)}; "
        f"<beta>={b.mean():.3f} ({b.min():.2f}-{b.max():.2f}) -> C2 {v(abs(b.mean()-0.50),0.17)}; "
        f"<log rc>={lc.mean():.2f} ({lc.min():.2f}-{lc.max():.2f}) -> C3 {v(abs(lc.mean()-1.14),0.22)}")

# Thermalisation time inside the domain (contact, lambda = 1)
say("")
say("=== C1: contact thermalisation time in the domain ===")
for mev in (6e-3, 1e-2, 1.8):
    sm = 1.48e15 * mev**5                      # cm^2/g
    for rho_kpc in (1e6, 1e7, 1e8):            # Msun/kpc^3
        rho = rho_kpc * 6.77e-32               # g/cm^3
        v = 1e8                                # cm/s (1000 km/s)
        t = 1 / (rho * sm * v) / 3.156e16      # Gyr
        say(f"m={mev:g} eV, rho={rho_kpc:.0e} Msun/kpc^3: t_coll = {t:.2e} Gyr (no Bose enhancement)")
open("/home/claude/gkr/dossier_1128/E/out_e1128.txt", "w").write("\n".join(out) + "\n")
