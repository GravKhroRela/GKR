"""Q1 sensitivity: halo mass and concentration shifts (scatter of Moster / DM14), charge fraction 0.84."""
import numpy as np
import common
from common import G, pstar, m200_from_mstar, NFW
from q1_sparc import read_master, read_rotmod, UD, UB
tab = read_master(); sel = sorted(n for n, r in tab.items() if r['Q'] <= 2 and r['Inc'] >= 30)
data = []
for n in sel:
    R, Vo, eV, Vg, Vd, Vb = read_rotmod(n)
    Lb = min(Vb[-1]**2*R[-1]/G/1e9, tab[n]['L']); Ms = (UD*(tab[n]['L']-Lb)+UB*Lb)*1e9
    gb = (Vg*abs(Vg)+UD*Vd*abs(Vd)+UB*Vb*abs(Vb))/R
    data.append((R, gb, pstar(gb), m200_from_mstar(Ms)))
def run(dlogM=0.0, dlogc=0.0, fch=1.0):
    dc = []
    for R, gb, p, m in data:
        h = NFW(m*10**dlogM); h0c = h.c
        if dlogc:
            h.c = h0c*10**dlogc; h.rs = h.r200/h.c; h.mu_c = np.log(1+h.c)-h.c/(1+h.c)
        gc = fch*h.g(R); ok = gb+p > 0
        dc.append(np.max(gc[ok]/(1.1025*(gb[ok]+p[ok])-gb[ok])))
    dc = np.array(dc)
    return np.mean(dc <= 1), np.median(dc), np.percentile(dc, 80)
print("| variante | frac 5% (D=1) | D_crit médian | D pour 80% |"); print("|---|---|---|---|")
for lab, kw in [("référence", {}), ("charge = 0,84 halo", dict(fch=0.84)), ("M200 −0,2 dex", dict(dlogM=-0.2)), ("M200 +0,2 dex", dict(dlogM=0.2)),
                ("c −0,11 dex", dict(dlogc=-0.11)), ("c +0,11 dex", dict(dlogc=0.11)), ("M200 −0,2 dex et c −0,11 dex", dict(dlogM=-0.2, dlogc=-0.11))]:
    f, m, q = run(**kw); print(f"| {lab} | {f:.2f} | {m:.2f} | {q:.2f} |")
