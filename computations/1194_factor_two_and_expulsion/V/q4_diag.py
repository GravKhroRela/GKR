"""Diagnostics for Q4: where do failing galaxies fail (inner vs outer), and how much."""
import numpy as np, importlib.util, os
spec = importlib.util.spec_from_file_location("q4", "/home/claude/gkr/dossier_1194/V/q4_sparc.py")
q4 = importlib.util.module_from_spec(spec); spec.loader.exec_module(q4)
rows = q4.read_mrt(os.path.join(q4.ROOT, "SPARC_Lelli2016c.mrt"))
sel = [r for r in rows if r["Q"] <= 2 and r["Inc"] >= 30]
out = []
for key in "abc":
    fails = []
    for r in sel:
        d = np.loadtxt(os.path.join(q4.ROOT, "rotmod", r["name"] + "_rotmod.dat"), comments="#")
        R, Vobs, eV, Vg, Vd, Vb = d.T[:6]
        gb = (Vg*abs(Vg) + .5*Vd*abs(Vd) + .7*Vb*abs(Vb))/R*q4.CONV
        ok = gb > 0; R, gb, Vobs, eV = R[ok], gb[ok], Vobs[ok], eV[ok]
        Lbul = min(Vb[-1]**2*d[-1,0]/q4.G/1e9, r["L"])
        Ms = 1e9*(.5*(r["L"]-Lbul)+.7*Lbul)
        Vf = r["Vflat"] if r["Vflat"] > 0 else Vobs[-1]
        M = {"a": q4.moster_M200(Ms), "b": min(q4.moster_M200(Ms), Ms/q4.NMO), "c": q4.M200_from_V200(Vf)}[key]
        gc = q4.g_nfw(R, M); p = q4.pstar(gb); gs = gb+p
        dev = (gb+np.maximum(p, gc/2))/gs-1
        if dev.max() > 0.05:
            i = dev.argmax()
            # observed check: chi2 of law vs rule against Vobs
            Vl = np.sqrt(gs/q4.CONV*R); Vr = np.sqrt((gb+np.maximum(p,gc/2))/q4.CONV*R)
            chil = np.mean(((Vobs-Vl)/eV)**2); chir = np.mean(((Vobs-Vr)/eV)**2)
            fails.append((r["name"], np.log10(Ms), np.log10(M), dev.max(), R[i]/R[-1], chil, chir))
    out.append(f"({key}) failing: {len(fails)}; median max dev {np.median([f[3] for f in fails])*100:.0f} %; "
               f"median R(max dev)/Rlast {np.median([f[4] for f in fails]):.2f}; "
               f"rule better than law vs Vobs (mean chi2) in {sum(f[6]<f[5] for f in fails)}/{len(fails)}")
    if key == "b":
        for f in sorted(fails, key=lambda x: -x[3]):
            out.append(f"   {f[0]:10s} logM*={f[1]:.2f} logM200={f[2]:.2f} maxdev={100*f[3]:.0f}% at R/Rlast={f[4]:.2f}  chi2 law {f[5]:.1f} rule {f[6]:.1f}")
txt = "\n".join(out); print(txt)
open("/home/claude/gkr/dossier_1194/V/q4_diag_out.txt","w").write(txt+"\n")
