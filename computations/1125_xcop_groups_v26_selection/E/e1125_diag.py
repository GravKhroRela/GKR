"""Diagnostics for X-COP C1: which radii fail and whether any variant is a contradiction."""
exec(open('/home/claude/gkr/dossier_1125/E/e1125.py').read().split('# ---------------- X-COP ----------------')[0])
import csv
rows = [r for r in csv.DictReader(l for l in open(f"{DATA}/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv") if not l.startswith("#"))]
lines = []
labels = ["0.1R500", "0.2R500", "0.5R500", "R500", "R200"]
ncontra = 0
for x in rows:
    R200 = float(x["R200_Mpc"]) * 1e3; R500 = float(x["R500_Mpc"]) * 1e3
    tot = NFW.from_delta(float(x["MHSE200"]) * 1e14, R200, float(x["c200"]))
    fg = float(x["fgas500"])
    radii = [0.1 * R500, 0.2 * R500, 0.5 * R500, R500, R200]
    agg = {l: [] for l in labels}
    for beta, ups, fre in VARIANTS:
        Mbcg = 1e12 * ups / 0.8; Re = 30 * fre
        Mb_fun = lambda r, beta=beta, Mbcg=Mbcg, Re=Re: fg * (r / R500)**beta * tot.M(r) + 0.008 * tot.M(r) + hern_M(Mbcg, Re, r)
        for l, (r, ratio, fs, ps, Dd, Dp, qa) in zip(labels, analyse(tot, Mb_fun, radii, x["name"])):
            obs, bad = classify(ratio, fs, ps)
            agg[l].append((ratio, obs, fs, ps, bad))
            ncontra += bad
    s = x["name"] + ": " + "; ".join(f"{l} ratio {min(v[0] for v in agg[l]):.2f}-{max(v[0] for v in agg[l]):.2f} frozen-stable {sum(v[2] for v in agg[l])}/8 pol-stable {sum(v[3] for v in agg[l])}/8 contra {sum(v[4] for v in agg[l])}" for l in labels)
    print(s); lines.append(s)
lines.append(f"total contradictions (cluster x radius x variant): {ncontra}")
print(lines[-1])
open('/home/claude/gkr/dossier_1125/E/out_e1125_diag.txt', 'w').write("\n".join(lines) + "\n")
