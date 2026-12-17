"""Q3 illustration: contrast required by the rule, A_req(b,q), on SPARC points (halo masses a, b, c).
A_req = [1 - b/(4a)]/(sqrt(1+a^2) - a), a = (b + 2p* - q)/4, clipped at 0."""
import numpy as np, importlib.util, os
spec = importlib.util.spec_from_file_location("q4", "/home/claude/gkr/dossier_1194/V/q4_sparc.py")
q4 = importlib.util.module_from_spec(spec); spec.loader.exec_module(q4)
rows = [r for r in q4.read_mrt(os.path.join(q4.ROOT, "SPARC_Lelli2016c.mrt")) if r["Q"] <= 2 and r["Inc"] >= 30]
out = []
for key in "abc":
    allA, spread = [], []
    for r in rows:
        d = np.loadtxt(os.path.join(q4.ROOT, "rotmod", r["name"] + "_rotmod.dat"), comments="#")
        R, Vobs, eV, Vg, Vd, Vb = d.T[:6]
        gb = (Vg*abs(Vg) + .5*Vd*abs(Vd) + .7*Vb*abs(Vb))/R*q4.CONV
        ok = gb > 0; R, gb, Vobs = R[ok], gb[ok], Vobs[ok]
        Lbul = min(Vb[-1]**2*d[-1,0]/q4.G/1e9, r["L"]); Ms = 1e9*(.5*(r["L"]-Lbul)+.7*Lbul)
        Vf = r["Vflat"] if r["Vflat"] > 0 else Vobs[-1]
        M = {"a": q4.moster_M200(Ms), "b": min(q4.moster_M200(Ms), Ms/q4.NMO), "c": q4.M200_from_V200(Vf)}[key]
        q = q4.g_nfw(R, M); p = q4.pstar(gb)
        a = (gb + 2*p - q)/4
        A = np.where(a > gb/4, (1 - gb/(4*np.maximum(a,1e-300)))/(np.sqrt(1+a*a)-a), 0.0)
        allA.append(A); spread.append(A.max()-A.min())
    A = np.concatenate(allA)
    out.append(f"({key}) points {A.size}: A_req median {np.median(A):.3f}, 10th pct {np.percentile(A,10):.3f}, "
               f"min {A.min():.3f}, frac A_req=0 {np.mean(A==0)*100:.1f} %, frac A_req<0.9 {np.mean(A<0.9)*100:.1f} %; "
               f"median within-galaxy range of A_req {np.median(spread):.3f}")
txt = "\n".join(out); print(txt)
open("/home/claude/gkr/dossier_1194/V/q3_areq_out.txt","w").write(txt+"\n")
