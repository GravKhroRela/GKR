"""Q1: state at infall (z = z(t_trunc)) of the 8 Read+2019 dSphs, pre-infall NFW at z_infall."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1107/V")
from cosmo import *
import core
print(f"# Planck18 H0={H0} Om={OM}; age={age0():.3f} Gyr; K_u={K_U:.2e} -> Vinf={vinf(K_U):.2f}")
print(f"# thresholds coex(z)=3.89+8.66/(1+z)^3: z=0 {thr_coex(0):.2f} z=1 {thr_coex(1):.2f} z=3 {thr_coex(3):.2f}")
print("# name ttrunc z_inf M200 c r200 R_edge R/r200 Vmax Ksp Vinf(Ksp) pol?  [lam(R12) at K_u relaxed; F_min/scale]")
res = []
for d in read_table():
    if d["type"] != "dSph": continue
    t = [x for x in __import__("csv").DictReader(l for l in open("/home/claude/depot_gkr/data/astro/read2019_table1.csv") if not l.startswith("#")) if x["name"] == d["name"]][0]
    tt = float(t["ttrunc"]); z = z_of_lookback(tt)
    line = []
    for zz, tag in ((z, "z_inf"), (0.0, "z=0")):
        p, r200, c = nfw_at(d["M200"], zz)
        R = edge(p, zz)
        o = make(p, R, zz, 500)
        Ks = o.K_spont()
        f, u = o.minimise(K_U)
        lam = np.sin(np.pi * u / 2)**2
        i = np.searchsorted(o.r[:-1], d["R12"])
        line.append((zz, c, r200, R, vmax(p), Ks, lam[min(i, len(lam)-1)], f / o.Fscale()))
    (z1, c, r200, R, vm, Ks, l12, fm), (_, c0, r2000, R0, vm0, Ks0, l120, fm0) = line
    pol = "POL" if Ks > K_U else "non"
    print(f"{d['name']:9s} {tt:5.2f} {z1:5.2f} {d['M200']:.2e} {c:5.2f} {r200:6.1f} {R:6.1f} {R/r200:4.2f} {vm:5.1f} "
          f"{Ks:.2e} {vinf(Ks):5.1f} {pol}  lam(R12)={l12:.2f} F={fm:+.2e} | z=0: c={c0:.1f} Vinf={vinf(Ks0):5.1f} lam={l120:.2f}")
    res.append((d["name"], z1, vinf(Ks)))
# sensitivity: M200 +-1 sigma (lognormal-ish) and c scatter 0.11 dex
print("\n# sensitivity at z_inf: Vinf(Ksp) for M200 x (1-e/M,1+e/M) and c x 10^(+-0.11)")
for d in read_table():
    if d["type"] != "dSph": continue
    z = [r[1] for r in res if r[0] == d["name"]][0]
    out = []
    for fm in (1 - d["M200e"] / d["M200"], 1 + d["M200e"] / d["M200"]):
        p, _, _ = nfw_at(d["M200"] * fm, z); out.append(vinf(make(p, edge(p, z), z, 400).K_spont()))
    for dc in (-0.11, 0.11):
        p, _, c = nfw_at(d["M200"], z); p, _, _ = nfw_at(d["M200"], z, c * 10**dc)
        out.append(vinf(make(p, edge(p, z), z, 400).K_spont()))
    print(f"{d['name']:9s} z={z:4.2f} M-1s {out[0]:5.1f} M+1s {out[1]:5.1f} c-0.11dex {out[2]:5.1f} c+0.11dex {out[3]:5.1f}")
