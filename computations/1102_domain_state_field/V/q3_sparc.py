"""Q2-Q3 SPARC: K_spont per galaxy and lambda(r) profiles for candidate K_u."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from sparc import *
K1 = np.pi * SIGS**2 / (2 * G)
mode = sys.argv[1]; qmax = int(sys.argv[2]); relaxed = len(sys.argv) > 3 and sys.argv[3] == "relaxed"
VINF = [8.8, 9.0, 10.7, 11.3, 20.0, 30.0]
T, names = galaxies(qmax)
print(f"# mode={mode} qmax={qmax} relaxed={relaxed} N={len(names)}; columns: name Q Vf R Vinf(Ks) then frac(lam>=0.9 over obs radii) for Vinf={VINF}")
res = []
for nm in names:
    o = make(nm, T[nm], mode=mode, relaxed=relaxed)
    Ks = o.K_spont()
    fr = []
    for v in VINF:
        K = K1 * v**2
        if K >= Ks:
            fr.append(0.0); continue
        f, lo, r, lam = lam_profile(o, K)
        fr.append(np.mean(lo >= 0.9))
    res.append(fr)
    print(f"{nm:12s} {T[nm]['Q']} {o.Vf:6.1f} {o.R:7.1f} {np.sqrt(Ks/K1):7.2f} " + " ".join(f"{x:5.3f}" for x in fr), flush=True)
res = np.array(res)
for j, v in enumerate(VINF):
    print(f"# Vinf={v}: frac galaxies with lam>=0.9 on >=90% radii = {np.mean(res[:, j] >= 0.9):.3f} ({np.sum(res[:, j] >= 0.9)}/{len(res)})")
