import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
from win import *
print("# window ]max Ksp(dSph) ; q05 Ksp(dIrr+SPARC Q1-2, N=171)[ in Vinf (km/s); Ku=sqrt(lo*hi)")
for mode, Vh, fac in [("read",200,2),("read",180,2),("read",220,2),("read",200,3),("nfw",200,2),("nfw",180,2),("nfw",220,2),("free",200,2)]:
    ks = ksp_all(mode, Vh, fac)
    lo, hi = window(ks); lo2, _ = window(ks, ("Fornax",))
    dsph = " ".join(f"{d['name']}={vinf(ks[d['name']]):.2f}" for d in D16)
    s = f"OPEN Ku={np.sqrt(lo*hi):.3e} Vinf={vinf(np.sqrt(lo*hi)):.2f}" if lo < hi else "CLOSED"
    s2 = f"OPEN Vinf_c={vinf(np.sqrt(lo2*hi)):.2f}" if lo2 < hi else "CLOSED"
    print(f"{mode:5s} Vh={Vh} fac={fac}: lo={vinf(lo):.2f} hi={vinf(hi):.2f} {s} | sans Fornax lo={vinf(lo2):.2f} {s2}\n    {dsph}", flush=True)
