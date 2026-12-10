#!/usr/bin/env python3
"""1119 V -- Q3: bar slowdown by the warm charge (F = 1), scaled on the 1115 V reference
(isotropic test-particle halo with the 1115 model-E law density in the model-E potential:
dOm/dt = -3.9 / -4.3 for A = 0.02 (two seeds), -2.6 for A = 0.01).
Scalings: rho at R_CR; rho at the halo resonances (ILR, CR, OLR of circular orbits); shell mass;
Chandrasekhar-type factor rho [erf X - 2X e^-X^2/sqrt(pi)] with the Jeans sigma.
Also: area-law check q_sph/a0 and vertical force K_z(1.1 kpc) without the plane layer."""
import pickle, numpy as np
from scipy.special import erf
import mw1119 as M
L = []
def P(s=""):
    print(s); L.append(s)
E = pickle.load(open("/home/claude/gkr/dossier_1115/V/mw_profiles.pkl", "rb"))["E (Rd 2.4, Sthin 33, bulge 1.5e10)"]
rE, rhoE, VcE = E["r"], E["rho_sph"], E["Vc"]          # rho in Msun/kpc^3, r 1..12 kpc
st = pickle.load(open("q2_store.pkl", "rb"))
D1 = pickle.load(open("q1_profiles.pkl", "rb"))
OMP = 35.5
REF = dict(A02=(-3.9, -4.3), A01=(-2.6,))

def jeans_sigma(r, rho, g):
    w = rho * g
    cum = np.concatenate([np.cumsum((0.5 * (w[1:] + w[:-1]) * np.diff(r))[::-1])[::-1], [0.0]])
    return np.sqrt((cum + rho[-1] * g[-1] * r[-1] / 2) / rho)
# reference halo of 1115: extend as in lcdm_testparticle (power laws outside 1-12 kpc, flat Vc beyond 12)
rr = np.geomspace(0.01, 600, 3000)
s_in = np.log(rhoE[4] / rhoE[0]) / np.log(rE[4] / rE[0]); s_out = np.log(rhoE[-1] / rhoE[-9]) / np.log(rE[-1] / rE[-9])
rhoRef = np.where(rr < 1, rhoE[0] * rr ** s_in, np.where(rr > 12, rhoE[-1] * (rr / 12) ** s_out, np.interp(rr, rE, rhoE)))
VcRef = np.where(rr < 1, VcE[0] * rr ** 0.5, np.where(rr > 12, VcE[-1], np.interp(rr, rE, VcE)))
sigRef = jeans_sigma(rr, rhoRef, VcRef ** 2 / rr)

def resonances(r, Vc2):
    V = np.sqrt(Vc2); Om = V / r
    k2 = 2 * Om / r * np.gradient(r * V, r)          # kappa^2 = (2 Om / R) d(R V)/dR
    kap = np.sqrt(np.maximum(k2, 0))
    out = {}
    for nm, fn in [("ILR", Om - kap / 2), ("CR", Om), ("OLR", Om + kap / 2)]:
        d = fn - OMP; idx = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
        out[nm] = [r[i] - d[i] * (r[i + 1] - r[i]) / (d[i + 1] - d[i]) for i in idx if r[i] > 0.2]
    return out
P("Resonances of circular orbits, Omega_p = 35.5 km/s/kpc:")
P(f"  1115 model E potential: {resonances(rr, VcRef**2)}")
r, rho, Vc2, sA, sB, gA, gB, Mc = st[("McM17", "law")]
P(f"  McM17 + law          : {resonances(r, Vc2)}")
P(f"  McM17 + NFW          : {resonances(r, st[('McM17','nfw')][2])}")

P()
P("Density ratio warm charge / 1115 reference halo, and scaled dOm/dt (km/s/kpc/Gyr)")
P("  case                 | rho(6.6) Msun/pc3 | ratio at: 2    4    5.1  6.6  8    10 kpc | shell 4-9 kpc | Chandra(5 kpc) | dOm/dt A=0.02 [rho(6.6)] [shell] | A=0.01")
def shell(r, rho, a=4, b=9):
    m = (r >= a) & (r <= b); return np.trapezoid(4 * np.pi * r[m] ** 2 * rho[m], r[m])
mRef = shell(rr, rhoRef)
def chandra(r, rho, sig, R=5.0):
    v = OMP * R; X = v / (np.sqrt(2) * np.interp(R, r, sig))
    return np.interp(R, r, rho) * (erf(X) - 2 * X / np.sqrt(np.pi) * np.exp(-X ** 2))
cRef = chandra(rr, rhoRef, sigRef)
rhoRef66 = np.interp(6.6, rr, rhoRef)
P(f"  reference (1115 E)   | {rhoRef66/M.PC3:.4f} | sigma_Jeans(6.6) = {np.interp(6.6, rr, sigRef):.0f} km/s")
cases = []
for key in [("McM17", "law"), ("McM17", "lawscaled"), ("disc-20%", "law"), ("disc+20%", "law"), ("McM17", "eilers"), ("McM17", "nfw")]:
    r, rho, Vc2, sA, sB, gA, gB, Mc = st[key]
    rat = [np.interp(x, r, rho) / np.interp(x, rr, rhoRef) for x in (2, 4, 5.1, 6.6, 8, 10)]
    sh = shell(r, rho) / mRef
    ch = chandra(r, rho, sA) / cRef
    f66 = rat[3]
    d02 = [x * f66 for x in REF["A02"]]; d02s = [x * sh for x in REF["A02"]]
    P(f"  {str(key):22s} | {np.interp(6.6, r, rho)/M.PC3:.4f} | " + " ".join(f"{x:4.2f}" for x in rat)
      + f" | {sh:4.2f} | {ch:4.2f} | {d02[0]:.1f} to {d02[1]:.1f}  [{d02s[0]:.1f} to {d02s[1]:.1f}] | {REF['A01'][0]*f66:.1f}")
    cases.append((key, f66, sh))
# local (Eilers-derivative) densities at 6.6 from Q1
P()
P("Local densities from Eilers et al. 2019 (Q1), scaled on rho(6.6) only:")
for lab, (ro, rl) in D1["res"].items():
    f = ro * M.PC3 / rhoRef66
    P(f"  baryons {lab:9s}: rho_obs(6.6) = {ro:.4f} -> ratio {f:.2f} -> dOm/dt(A=0.02) = {-3.9*f:.1f} to {-4.3*f:.1f};  A=0.01: {-2.6*f:.1f}")
for ro in (0.0081, 0.0107):
    f = ro * M.PC3 / rhoRef66
    P(f"  Vc(6.6) -/+3 %: rho = {ro:.4f} -> {-3.9*f:.1f} to {-4.3*f:.1f}")
P()
P("Window: Chiba, Friske & Schoenrich 2021: -4.5 +- 1.4 (2 sigma: -7.3 .. -1.7); Archer et al.: -2.2 (+1.5/-2.5)")

# ------------------------------------------------ area law and Kz
P()
P("Area law (spherical): q_sph/a0 = G Mc(<r)/(a0 r^2) must stay <= 1")
for key in [("McM17", "law"), ("McM17", "lawscaled"), ("McM17", "eilers"), ("disc-20%", "law"), ("McM17", "nfw")]:
    r, rho, Vc2, sA, sB, gA, gB, Mc = st[key]
    qs = M.G * Mc / (M.A0 * r ** 2)
    m = r < 30
    P(f"  {str(key):22s}: max q_sph/a0 = {qs[m].max():.3f} at r = {r[m][np.argmax(qs[m])]:.2f} kpc; at 0.1/1/6.6 kpc: "
      + ", ".join(f"{np.interp(x, r, qs):.3f}" for x in (0.1, 1, 6.6)))

P()
P("Vertical force at R0 = 8.122 kpc, |z| = 1.1 kpc (slab approximation, Ca): K_z/2piG = Sigma_b(<1.1) + 2*1.1kpc*rho_c(R0)")
R0 = 8.122; z = 1.1
mc = M.MCM
Sb = (mc["thin"]["S0"] * np.exp(-R0 / mc["thin"]["Rd"]) * (1 - np.exp(-z / mc["thin"]["zd"]))
      + mc["thick"]["S0"] * np.exp(-R0 / mc["thick"]["Rd"]) * (1 - np.exp(-z / mc["thick"]["zd"])))
for p in (mc["HI"], mc["H2"]):
    Sb += p["S0"] * np.exp(-p["Rm"] / R0 - R0 / p["Rd"]) * np.tanh(z / (2 * p["zd"]))
Sb /= M.PC2
for key in [("McM17", "law"), ("McM17", "lawscaled"), ("McM17", "nfw")]:
    r, rho, *_ = st[key]
    rc = np.interp(R0, r, rho) / M.PC3
    P(f"  {str(key):22s}: Sigma_b(<1.1) = {Sb:.1f}, rho_c(R0) = {rc:.4f}, K_z/2piG ~ {Sb + 2*1100*rc:.1f} Msun/pc^2  (Bovy & Rix 2013: 68 +- 4)")
open("out_q3_friction.txt", "w").write("\n".join(L) + "\n")
