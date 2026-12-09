"""Post-process MC arrays: nan-robust window (failed fits dropped), per-object rank of Fornax."""
import sys, glob; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
from win import *
names = [d["name"] for d in D16]; isd = np.array([d["type"] == "dSph" for d in D16])
for f in sorted(glob.glob("/home/claude/gkr/dossier_1103/V/mc_*.npy")):
    a = np.load(f); K = a[:, 3:]
    nf = np.sum(~np.isfinite(K), axis=0)
    lo = np.nanmax(K[:, isd], axis=1)
    lo2 = np.nanmax(np.delete(K[:, isd], names.index("Fornax"), axis=1), axis=1)
    hi = np.array([np.quantile(np.concatenate([k[~isd][np.isfinite(k[~isd])], SP]), 0.05) for k in K])
    op = lo < hi
    s = f"{f.split('/')[-1]:28s} N={len(a)} echecs ajustement={dict((names[i], int(nf[i])) for i in np.where(nf)[0])}  P(open)={op.mean():.3f}  P(open sans Fornax)={np.mean(lo2<hi):.3f}"
    if op.any(): s += f"  Vinf(Ku|open) med={np.median(vinf(np.sqrt(lo[op]*hi[op]))):.2f}"
    s += f"  Vinf lo med={np.median(vinf(lo)):.2f} hi med={np.median(vinf(hi)):.2f} [{np.percentile(vinf(hi),16):.2f},{np.percentile(vinf(hi),84):.2f}]"
    print(s)
