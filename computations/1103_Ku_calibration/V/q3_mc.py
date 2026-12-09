"""Q3 Monte Carlo: rho150 (split normal), M200 (lognormal sigma_ln=err/M, or truncated normal), optional rperi."""
import sys, time; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
from win import *
ND = int(sys.argv[1]); mode = sys.argv[2]; mdist = sys.argv[3]; userp = sys.argv[4] == "rp"; Vh = float(sys.argv[5]) if len(sys.argv) > 5 else 200.0
rng = np.random.default_rng(1103)
def splitn(m, ep, em):
    z = rng.standard_normal()
    return m + z * (ep if z > 0 else em)
res = []; t0 = time.time()
for i in range(ND):
    pert = {}
    for d in D16:
        r = -1
        while r <= 0.05 * d["rho150"]: r = splitn(d["rho150"], d["rep"], d["rem"])
        if mdist == "logn":
            M = d["M200"] * np.exp(d["M200e"] / d["M200"] * rng.standard_normal())
        else:
            M = -1
            while M <= 0.05 * d["M200"]: M = d["M200"] + d["M200e"] * rng.standard_normal()
        rp = d.get("rp")
        if userp and rp is not None:
            rp = -1
            while rp <= 10: rp = splitn(d["rp"], d["rp_ep"], d["rp_em"])
        pert[d["name"]] = (r, M, rp)
    ks = ksp_all(mode, Vh, 2.0, n=300, pert=pert)
    lo, hi = window(ks); lo2, _ = window(ks, ("Fornax",))
    res.append([lo, hi, lo2] + [ks[d["name"]] for d in D16])
res = np.array(res)
np.save(f"/home/claude/gkr/dossier_1103/V/mc_{mode}_{mdist}_{sys.argv[4]}_{int(Vh)}.npy", res)
lo, hi, lo2 = res[:, 0], res[:, 1], res[:, 2]
print(f"# MC N={ND} mode={mode} M200={mdist} rperi={'varied' if userp else 'fixed'} Vh={Vh}  ({time.time()-t0:.0f}s)")
print(f"P(window open) = {np.mean(lo < hi):.3f} ;  sans Fornax = {np.mean(lo2 < hi):.3f}")
ok = lo < hi
if ok.any():
    Ku = np.sqrt(lo[ok] * hi[ok]); print(f"Vinf(Ku) when open: median {np.median(vinf(Ku)):.2f}, 16-84% {np.percentile(vinf(Ku),16):.2f}-{np.percentile(vinf(Ku),84):.2f}")
print(f"Vinf lo: median {np.median(vinf(lo)):.2f} [{np.percentile(vinf(lo),16):.2f},{np.percentile(vinf(lo),84):.2f}] ; hi: median {np.median(vinf(hi)):.2f} [{np.percentile(vinf(hi),16):.2f},{np.percentile(vinf(hi),84):.2f}]")
for j, d in enumerate(D16):
    v = vinf(res[:, 3 + j]); print(f"  {d['name']:9s} Vinf(Ksp) median {np.nanmedian(v):6.2f} 16-84% [{np.nanpercentile(v,16):6.2f},{np.nanpercentile(v,84):6.2f}]")
