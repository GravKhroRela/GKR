"""Q5: outer transition layer at the retained K_u (V_inf=10.7): r where lam<0.9 / <0.1, lam at 100/300/500 kpc."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from sparc import *
K1 = np.pi * SIGS**2 / (2 * G)
vinf = float(sys.argv[1]) if len(sys.argv) > 1 else 10.7
relaxed = len(sys.argv) > 2 and sys.argv[2] == "relaxed"
K = K1 * vinf**2
T, names = galaxies(2)
print(f"# K={K:.3e} (V_inf={vinf}) relaxed={relaxed}; name Vf R r(lam<0.9) r(lam<0.1) r25(rho=25.1rhobar) lam(100) lam(300) lam(500)")
rows = []
for nm in names:
    o = make(nm, T[nm], relaxed=relaxed)
    f, lo, r, lam = lam_profile(o, K)
    i9 = np.where(lam < 0.9)[0]; i1 = np.where(lam < 0.1)[0]
    # first radius beyond the observed region where lam drops
    out = r > o.robs[-1]
    r9 = r[out][lam[out] < 0.9][0] if np.any(lam[out] < 0.9) else np.nan
    r1 = r[out][lam[out] < 0.1][0] if np.any(lam[out] < 0.1) else np.nan
    r25 = o.Vf / np.sqrt(FOURPIG * 25.1 * RHOBAR)
    l = [np.interp(x, r, lam, right=0.0) for x in (100, 300, 500)]
    rows.append((o.Vf, o.R, r9, r1, r25, *l))
    print(f"{nm:12s} {o.Vf:6.1f} {o.R:7.1f} {r9:7.1f} {r1:7.1f} {r25:7.1f} {l[0]:.3f} {l[1]:.3f} {l[2]:.3f}", flush=True)
a = np.array(rows)
for lo_, hi_ in ((0, 60), (60, 120), (120, 400)):
    m = (a[:, 0] >= lo_) & (a[:, 0] < hi_)
    print(f"# Vf in [{lo_},{hi_}) N={m.sum()}: median r9/R={np.nanmedian(a[m,2]/a[m,1]):.2f} r1/R={np.nanmedian(a[m,3]/a[m,1]):.2f} "
          f"(r1-r9)/R={np.nanmedian((a[m,3]-a[m,2])/a[m,1]):.2f} r9 median={np.nanmedian(a[m,2]):.0f} kpc; lam(300) median={np.median(a[m,6]):.2f}; lam(500) median={np.median(a[m,7]):.2f}")
