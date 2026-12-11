"""Q2 sensitivity: bin baryonic masses shifted by -0.1/+0.1 dex (halo from Kravtsov via the shifted M_b)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1142/V")
import lib1142 as L
import importlib
base = list(L.LMB)
src = open("/home/claude/gkr/dossier_1142/V/q2_lensing.py").read().split("print(\"data:")[0]
for dl in (-0.1, 0.1):
    L.LMB[:] = [x + dl for x in base]
    ns = {}; exec(src, ns)
    for cgm, scat, env in ((0, 0.0, 0), (1, 0.2, 1)):
        for fac in (1, 2):
            r = ns["stats"](cgm, scat, env, fac)
            print(f"dlogMb={dl:+.1f} CGM={cgm} scat={scat} env={env} x{fac}: law c3 {r['law']['c3']:6.1f} cc3 {r['law']['cc3']:6.1f} z {r['law']['z']:+5.2f} | ex c3 {r['ex']['c3']:6.1f} cc3 {r['ex']['cc3']:6.1f} z {r['ex']['z']:+5.2f}", flush=True)
