import sys; sys.path.insert(0,'computations/812_superspirals_bis/V')
import v812 as m, numpy as np
d=m.lire("computations/812_superspirals_bis/data/diteodoro23_ar5iv_2nd_extraction.csv")
for kw in [dict(),dict(conv="M3")]:
    r=m.analyse(d,**kw)
    for x in r:
        if x['cls']=='H' or abs(x['zL']-2)<0.1 or abs(x['zF']-2)<0.1:
            print(kw,x['name'],f"zL={x['zL']:.5f} zF={x['zF']:.5f} dL={x['dL']:.5f} dF={x['dF']:.5f}",x['cl'])
# sensitivity : 401 radii instead of 41
import numpy as np
m.rayons=lambda Rd,fen: np.linspace(fen[0]*Rd,fen[1]*Rd,401)
r=m.analyse(d); v=m.verdict(r); print("401 radii:",v['v'],f"{v['m']:+.5f}±{v['e']:.5f}",[ (x['name'],round(x['zF'],4)) for x in r if x['cls']=='H'])
