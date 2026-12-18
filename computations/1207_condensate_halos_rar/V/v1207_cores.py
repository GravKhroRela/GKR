"""V-1207 step 4: issue (b) quantified. Full condensate halo (F=1 and F=1-f_b) with a Burkert core
r0 = k * r_s (same M200): how large must the core be for shift and added scatter <= 0.03/0.05 dex?"""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1207/V")
sys.dont_write_bytecode = True
import warnings
warnings.filterwarnings("ignore")
import v1207_core as C
exec(open("/home/claude/gkr/dossier_1207/V/v1207_halos.py").read().split('print("\\n== halo properties')[0])
P = halo_props("moster")
for F in [1.0, 1 - C.FB]:
    print(f"F={F:.2f}")
    for k in [1, 2, 4, 8, 16, 32]:
        gh = np.array([C.g_of_menc(C.menc_burkert(r, P[g]["M200"], k * P[g]["rs"]), r) for g, r in zip(names, R)])
        d = np.log10(C.a_of_gN(gbar + F * gh, arot0) / C.a_of_gN(gbar, arot0))
        a1, s1, l1 = C.fit(gbar + F * gh, gobs, sobs)
        r0med = np.median([k * P[g]["rs"] for g in gals])
        r0R200 = np.median([k * P[g]["rs"] / C.r200_kpc(P[g]["M200"]) for g in gals])
        print(f"  k={k:3d} (median r0={r0med:7.1f} kpc = {r0R200:5.2f} R200): shift median {np.median(d):+.3f} low {np.median(d[low]):+.3f}"
              f" std {np.std(d):.3f} | refit a_rot {a1/C.A0:.3f} a0, added sigma_int {np.sqrt(max(s1**2-sint0**2,0)):.3f}, dlnL {l1-lnL0:+.1f}")
