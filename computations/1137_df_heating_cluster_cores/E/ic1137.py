"""Dossier 1137 (E): initial conditions. Frozen cluster-core charge = (1-fb) NFW, sampled from its Eddington
distribution function in the potential (charge NFW + static in-situ BCG seed). Only particles bound below the
potential at R_CUT are live; the rest of the charge is a static spherical remainder. Particles are oversampled
toward the centre (mass weights keep the phase-space mass density exact). Satellites carry stars (Hernquist) and
charge: 'law' (GKR phantom of the law), 'none', or 'nfw' (cuspy truncated subhalo). Units kpc, km/s, Msun.
Usage: python3 -I ic1137.py M200 Mstar Re fex variant N seed outprefix
"""
import sys, numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.interpolate import interp1d

G = 4.30091e-6; A0 = 3493.0; H = 0.7; Z = 0.25; OM = 0.3; FB = 0.156
RHO_CRIT = 277.5 * H**2 * (OM * (1 + Z)**3 + 1 - OM)
M200, MS, RE, FEX = map(float, sys.argv[1:5]); VAR = sys.argv[5]; N = int(sys.argv[6]); SEED = int(sys.argv[7]); OUT = sys.argv[8]
R_CUT = 800.0
rng = np.random.default_rng(SEED)

def c200(M):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * Z**1.21); b = -0.101 + 0.026 * Z
    return 10**(a + b * np.log10(M * H / 1e12))
c = c200(M200); R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3); rs = R200 / c
mf = lambda x: np.log(1 + x) - x / (1 + x)
rho_s = (1 - FB) * M200 / (4 * np.pi * rs**3 * mf(c))
rho_c = lambda r: rho_s / ((r / rs) * (1 + r / rs)**2)
Mc = lambda r: 4 * np.pi * rho_s * rs**3 * mf(r / rs)
Phic = lambda r: -4 * np.pi * G * rho_s * rs**3 * np.log(1 + r / rs) / r
# size-mass relation of early types (Shen+03): log Re = 0.56 log M - 5.54
re_of = lambda m: 10**(0.56 * np.log10(m) - 5.54)
Mseed = (1 - FEX) * MS; aseed = re_of(Mseed) / 1.815
Phis = lambda r: -G * Mseed / (r + aseed)
Psi = lambda r: -(Phic(r) + Phis(r))

# Eddington f(eps) for the charge in the total potential
rg = np.logspace(-3, 5, 4000)
psi_g = Psi(rg); rho_g = rho_c(rg)
lp = np.log(psi_g[::-1]); lr = np.log(rho_g[::-1])          # increasing psi
dlr = np.gradient(lr, lp); d2 = np.gradient(dlr, lp)
psi_i = psi_g[::-1]; rho_i = rho_g[::-1]
drho = rho_i / psi_i * dlr
d2rho = rho_i / psi_i**2 * (d2 + dlr**2 - dlr)
d2f = interp1d(psi_i, d2rho, bounds_error=False, fill_value=0.0)
def f_edd(e):
    # int_0^e d2rho/dpsi2 dpsi/sqrt(e-psi), substitution psi = e - u^2
    um = np.sqrt(e - psi_i[0]); u = np.concatenate([[0], np.logspace(np.log10(um * 1e-7), np.log10(um), 5000)])
    val = 2 * np.trapezoid(d2f(e - u**2), u)
    return val / (np.sqrt(8) * np.pi**2)
P0 = psi_i[-1]
# grid in (P0 - eps), logarithmic on both ends
xg = np.unique(np.concatenate([np.logspace(np.log10(P0 * 1e-6), np.log10(P0 * 0.5), 500), P0 - np.logspace(np.log10(P0 * 1e-6), np.log10(P0 * 0.5), 300)]))
eg = P0 - xg
eg = eg[(eg > psi_i[0] * 1.001)]
fg = np.array([f_edd(e) for e in eg])
assert np.all(fg > 0), "negative DF"
lf = interp1d(np.log(P0 - eg), np.log(fg), bounds_error=False, fill_value="extrapolate")
fE = lambda e: np.exp(lf(np.log(np.clip(P0 - e, P0 * 1e-9, None))))
ecut = Psi(R_CUT)

# live density
rl = np.logspace(-1.5, np.log10(R_CUT), 300)
def rho_live(r):
    p = Psi(r)
    if p <= ecut:
        return 0.0
    u = np.linspace(0, np.sqrt(p - ecut), 400)          # eps = p - u^2
    return 4 * np.pi * np.trapezoid(fE(p - u**2) * np.sqrt(2) * u * 2 * u, u)
rhol = np.array([rho_live(r) for r in rl])
frac_live = rhol / rho_c(rl)
# oversampling weight
w = (rl + 30.0) / rl
pdf = 4 * np.pi * rl**2 * rhol * w
cdf = cumulative_trapezoid(pdf, rl, initial=0); cdf /= cdf[-1]
Mlive_tot = np.trapezoid(4 * np.pi * rl**2 * rhol, rl)
r = np.interp(rng.random(N), cdf, rl)
wint = np.interp(r, rl, w)
mass = (1.0 / wint); mass *= Mlive_tot / mass.sum()
# energies: inverse CDF of f(eps) sqrt(psi-eps) on [ecut, psi(r)]
eps = np.empty(N)
K = 300
for s in range(0, N, 20000):
    rr = r[s:s + 20000]; p = Psi(rr)
    t = np.linspace(0, 1, K)
    E = ecut + (p - ecut)[:, None] * (1 - (1 - t[None, :])**2)   # denser near psi
    dens = fE(E) * np.sqrt(np.clip(p[:, None] - E, 0, None))
    cd = cumulative_trapezoid(dens, E, axis=1, initial=0); cd /= cd[:, -1:]
    uu = rng.random(len(rr))
    eps[s:s + 20000] = [np.interp(uu[k], cd[k], E[k]) for k in range(len(rr))]
v = np.sqrt(2 * np.clip(Psi(r) - eps, 0, None))
def iso(n):
    ct = rng.uniform(-1, 1, n); ph = rng.uniform(0, 2 * np.pi, n); st = np.sqrt(1 - ct**2)
    return np.stack([st * np.cos(ph), st * np.sin(ph), ct], 1)
pos = r[:, None] * iso(N); vel = v[:, None] * iso(N)

# static charge remainder table M_static(<r)
rt = np.logspace(-2, 4, 1200)
# inside rl[0] keep the live/total fraction constant
fr = np.interp(rt, rl, frac_live, left=frac_live[0], right=0.0)
rho_st = rho_c(rt) * (1 - fr)
Mst = cumulative_trapezoid(4 * np.pi * rt**2 * rho_st, rt, initial=0) + 4 * np.pi * rho_st[0] * rt[0]**3 / 2

# satellites
sats = [2e11] * 3 + [7.5e10] * 4 + [2.5e10] * 6
sats = np.array(sats); sats *= FEX * MS / sats.sum()
if VAR == "control":
    sats = np.array([])
ns = len(sats)
satlines = []
rr_s = np.logspace(-2, 3, 400)
for j, m in enumerate(sats):
    a = re_of(m) / 1.815
    Ms_r = m * rr_s**2 / (rr_s + a)**2
    if VAR == "law":
        gb = G * Ms_r / rr_s**2
        lo = np.zeros_like(gb); hi = np.full_like(gb, A0 * (1 - 1e-13))
        for _ in range(90):
            mid = 0.5 * (lo + hi); fv = 2 * mid * ((1 - mid / A0)**-0.5 - 1) - gb
            lo = np.where(fv < 0, mid, lo); hi = np.where(fv < 0, hi, mid)
        q = 0.5 * (lo + hi)
        Mch = rr_s**2 * q / G
        Mch = np.maximum.accumulate(Mch)
    elif VAR == "nfw":
        Mh = 30 * m; cs = c200(Mh); R2 = (3 * Mh / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3); rss = R2 / cs
        Mch = (1 - FB) * Mh * mf(rr_s / rss) / mf(cs)
    else:
        Mch = np.zeros_like(rr_s)
    R0 = rng.uniform(80, 200); n0 = iso(1)[0]
    vc = np.sqrt(G * (Mc(R0) + Mseed * R0**2 / (R0 + aseed)**2) / R0)
    t = np.cross(n0, iso(1)[0]); t /= np.linalg.norm(t)
    satlines.append((m, a, R0 * n0, 0.5 * vc * t, Mch))
# write binary inputs
with open(OUT + "_part.bin", "wb") as fh:
    np.array([N], np.int64).tofile(fh)
    np.concatenate([pos, vel, mass[:, None]], 1).astype(np.float64).tofile(fh)
with open(OUT + "_tab.bin", "wb") as fh:
    np.array([len(rt), ns, len(rr_s)], np.int64).tofile(fh)
    np.array([Mseed, aseed], np.float64).tofile(fh)
    rt.tofile(fh); Mst.tofile(fh); rr_s.tofile(fh)
    for (m, a, x, vv, Mch) in satlines:
        np.array([m, a, *x, *vv], np.float64).tofile(fh); Mch.astype(np.float64).tofile(fh)
np.savez(OUT + "_meta.npz", rs=rs, R200=R200, rho_s=rho_s, Mseed=Mseed, aseed=aseed, rt=rt, Mst=Mst,
         Mlive=Mlive_tot, sats=sats, rl=rl, frac_live=frac_live)
print(f"c={c:.2f} rs={rs:.0f} R200={R200:.0f} N={N} Mlive={Mlive_tot:.3e} live frac at 10/50/100 kpc = "
      f"{np.interp(10, rl, frac_live):.3f}/{np.interp(50, rl, frac_live):.3f}/{np.interp(100, rl, frac_live):.3f}; "
      f"sats={ns} total {sats.sum() if ns else 0:.2e}; seed {Mseed:.2e} a={aseed:.1f}")
