"""Q1: joint cold equilibrium charge + u (latent-heat force included), 1D radial.
Start: law up to r_ex with the full inventory (sharp edge). BC: u=0 at R (fixed: R=r_ex or R=2r_ex) or at the moving charge edge."""
import sys, time
from lib1114 import *
from q2_scan import inventory

cases = [(V, K, Rf, bc) for V in [50, 100, 200] for K in [KU, KU / 5] for (Rf, bc) in [(1.0, "fixed"), (2.0, "fixed")]]
cases += [(100, KU, 1.0, "edge"), (100, KU / 5, 1.0, "edge"), (200, KU / 5, 1.0, "edge")]
if len(sys.argv) > 1:
    cases = [cases[int(i)] for i in sys.argv[1:]]
print("V  K/KU  R/r_ex bc    | r_ex  R_end  r_edge  held  r09   bump  r_bump  qmax/a0   (lengths kpc)")
for V, K, Rf, bc in cases:
    t0 = time.time()
    Mb = Mb_of_V(V); h, rex = inventory(Mb, 2)
    rex = min(rex, h.Rw)
    J = Joint(Mb, h.a, h.Mc_tot, rex, Rf * rex, K=K, n=300, bc=bc)
    J.Mr = np.minimum(J.Mr, h.Mc_tot)
    J.run(nit=120 if bc == "edge" else 80)
    d = J.diag()
    print(f"{V:3d} {K/KU:.1f} {Rf:4.1f} {bc:6s} | {rex:5.0f} {J.R:6.1f} {d['r_edge']:6.1f} {d['held']:5.2f} {d['r09']:6.1f} {d['bump']:5.2f} {d['r_bump']:6.1f} {d['qmax']:6.3f}"
          f"   [{time.time()-t0:.0f}s]", flush=True)
    # profile excerpt
    rg, ra, la = d["rg"], d["ratio"], d["lam"]
    sel = [np.argmin(np.abs(rg - x)) for x in [5, 10, 20, 40, 80, 150, 300] if x < rg[-1]]
    print("      r:", " ".join(f"{rg[i]:6.0f}" for i in sel))
    print("  Vc/Vl:", " ".join(f"{ra[i]:6.2f}" for i in sel))
    print("    lam:", " ".join(f"{la[i]:6.2f}" for i in sel), flush=True)
