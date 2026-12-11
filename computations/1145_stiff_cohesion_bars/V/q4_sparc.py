#!/usr/bin/env python3
"""1145 V -- Q4a: SPARC cost of the cohesion needed by the bar, by log-interpolation of the 1092 E
summary (149 galaxies, D, i, Upsilon_d free; dchi2 relative to the law alone).  n=0 <-> form A
(kappa constant), n=2 <-> form B.  Beyond kappa0 = 3 there is no data: reported as '> value at 3'."""
import json, numpy as np
d = json.load(open("/home/claude/gkr/dossier_1092/E/e1092_summary.json"))
lines = []
def P(s):
    print(s); lines.append(s)
def table(n):
    T = d[f"n={n}"]["T1"]
    ks = sorted(T, key=float)
    k = np.array([0.0] + [float(x) for x in ks])
    tot = np.array([0.0] + [T[x]["dchi2"] for x in ks])
    cl = {c: np.array([0.0] + [T[x]["by_class"][c] for x in ks]) for c in ("dwarf", "LSB", "HSB")}
    return k, tot, cl
def interp(k, y, kq):
    lk = np.log10(np.maximum(k, 1e-3)); lk[0] = np.log10(0.01) - 0.5   # law alone placed at 0.003
    if kq > k[-1]:
        return np.nan
    return float(np.interp(np.log10(kq), lk, y))
for n, form in [(0, "A"), (2, "B")]:
    k, tot, cl = table(n)
    best = tot.min()
    P(f"\n== 1092 n={n} (form {form}); grid {list(k)}; best global dchi2 = {best:.0f} at kappa0 = {k[np.argmin(tot)]}")
    P("  kappa | dchi2 total | vs best | dwarf  LSB  HSB | C3 acceptable (<=0) / 'sans cout' (<= best+100)")
    for kq in [0.03, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0]:
        t = interp(k, tot, kq)
        if np.isnan(t):
            P(f"  {kq:6.2f} | > {tot[-1]:.0f} (beyond grid; monotone rise above 1) | > {tot[-1]-best:.0f} | "
              f"dwarf > {cl['dwarf'][-1]:.0f}, HSB > {cl['HSB'][-1]:.0f} | NO / NO")
            continue
        c = [interp(k, cl[x], kq) for x in ("dwarf", "LSB", "HSB")]
        P(f"  {kq:6.2f} | {t:8.0f} | {t-best:+6.0f} | {c[0]:6.0f} {c[1]:5.0f} {c[2]:5.0f} | "
          f"{'yes' if t <= 0 else 'NO'} / {'yes' if t <= best + 100 else 'no'}")
open("/home/claude/gkr/dossier_1145/V/out_q4_sparc.txt", "w").write("\n".join(lines) + "\n")
