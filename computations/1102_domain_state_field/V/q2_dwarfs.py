"""Q2: K_crit (spontaneous, global) for the 8 dSph and 13 isolated dwarfs; variants."""
import sys, csv; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *

K1 = np.pi * SIGS**2 / (2 * G)          # K_u <-> V_inf: K = K1 * V_inf^2
def vinf(K): return np.sqrt(K / K1)

def K90(o, rh, Ks):
    def ok(K):
        f, u = o.minimise(K)
        return np.sin(np.pi * np.interp(rh, o.r[:-1], u) / 2)**2 >= 0.9
    lo, hi = 0.02 * Ks, Ks
    if not ok(lo): return 0.0
    while hi / lo > 1.01:
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    return lo

def rows(path):
    with open(path) as f:
        return [r for r in csv.DictReader(l for l in f if not l.startswith("#") and l.strip())]

sats = rows("/home/claude/depot_gkr/data/astro/dsph_847.csv")
iso = rows("/home/claude/depot_gkr/data/astro/isolated_855.csv")
NONPOL = {"AntliaB", "Aquarius", "Cetus", "LeoT", "Phoenix", "Tucana"}

variant = sys.argv[1] if len(sys.argv) > 1 else "base"
fac = 3.0 if variant == "jac3" else 2.0
V2fac = 2.0 if variant == "V2s2" else 3.0
relaxed = variant == "relaxed"
dowall_sat = variant == "satwall"
print("# K_glob = K_spont to <1% (check_bifurcation.py); K90 = largest K with lambda(r_h) >= 0.9 (minimiser from u=1)")
print(f"# variant={variant}  K1={K1:.4e} Msun (km/s)^2/kpc  (V_inf = sqrt(K/K1) km/s)")
print("# kind name sigma V rc R R/rc  K_spont V_inf(Ks)  K90 V_inf(K90)")
out = []
for r in sats:
    s = float(r["sig"]); V = np.sqrt(V2fac) * s; rc = float(r["rh_sph"]) / 1e3
    R = wall_radius(V, rc) if dowall_sat else jacobi(V, rc, float(r["rperi"]), fac=fac)
    o = cored_iso(V, rc, R, relaxed=relaxed)
    Ks = o.K_spont(); Kg = K90(o, rc, Ks)
    out.append(("sat", r["nom"], s, V, rc, R, Ks, Kg))
for r in iso:
    s = float(r["sig"]); V = np.sqrt(V2fac) * s; rc = float(r["rh"]) / 1e3
    R = wall_radius(V, rc)
    o = cored_iso(V, rc, R, relaxed=relaxed)
    Ks = o.K_spont(); Kg = K90(o, rc, Ks)
    kind = "iso_N" if r["nom"] in NONPOL else "iso_P"
    out.append((kind, r["nom"], s, V, rc, R, Ks, Kg))
for k, n, s, V, rc, R, Ks, Kg in out:
    print(f"{k:6s} {n:12s} {s:5.2f} {V:6.2f} {rc:6.3f} {R:8.2f} {R/rc:8.1f}  {Ks:.3e} {vinf(Ks):6.2f}  {Kg:.3e} {vinf(Kg):6.2f}")
np.save(f"/home/claude/gkr/dossier_1102/V/dwarfs_{variant}.npy", np.array([(k, n, Ks, Kg) for k, n, s, V, rc, R, Ks, Kg in out], dtype=object), allow_pickle=True)
