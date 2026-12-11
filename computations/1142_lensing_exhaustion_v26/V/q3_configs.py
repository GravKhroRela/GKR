"""Q3: the note's five configurations; thin-wall radius, K_R, K_1, (sq/R - H_d/2), saturation (1-zeta) q >= q_s, width;
then the same with the Kravtsov inventory (x1, x2). Also the N=0 q_s intervals."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1142/V")
from lib1142 import *
s = 248.0**2; Pi1 = 2.6e7; g0 = 4 * np.pi * G; B = g0 * Pi1
qs = 2.0; Lc = 750.0; zeta = 0.85; ell = np.sqrt(0.1); a0 = 3493.0
def U1n(p):
    sp = np.sqrt(1 - p / a0); return p**2 * (4 * (2 + sp) / (3 * (1 + sp)**2) - 0.5)
def dU1(p, h=1e-5): return (U1n(p + h) - U1n(p - h)) / (2 * h)
def qlaw(gb): return brentq(lambda q: dU1(q) - q - gb, 1e-8, 0.999 * a0)
def report(M, R, tag):
    q = G * M / R**2; Hd = B + U1n(q)
    KR = (s * qs + 5 * Lc * q**2) / R - 2 * q * dU1(q)
    K1 = 2 * q * (s / R - dU1(q))
    Sh = s * q / R - Hd / 2
    bal = (R * Hd - s * qs - Lc * q**2) / (s * qs + Lc * q**2)
    w = ell * np.sqrt(1 + qs**2 / q**2)
    return f"{tag}: R={R:6.1f} q={q:6.2f} d=(1-z)q={(1-zeta)*q:5.2f}{'(sat)' if (1-zeta)*q>=qs else '(UNSAT)'} K_R/B={KR/B:5.2f} K_1/B={K1/B:5.2f} (sq/R-Hd/2)/B={Sh/B:5.2f} bal.resid={bal:+.2f} 8w/3={8*w/3:.4f}"
def Rthin(M):
    f = lambda R: R * (B + U1n(G * M / R**2)) - s * qs - Lc * (G * M / R**2)**2
    rr = np.geomspace(np.sqrt(G * M / (0.99 * a0)), 1e4, 4000); v = np.array([f(x) for x in rr])
    roots = [brentq(f, rr[i], rr[i + 1]) for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]]
    return roots
cfg = [(3e9, 250, 286), (3e10, 260, 434), (6e10, 360, 548), (1e11, 450, 645), (1e11, 540, 686)]
print("== note's model: g_b = G Mb/(r+0.015 r_ex)^2, charge at the law to r_ex, M = r_ex^2 q(r_ex)/G")
for Mb, rex, Rt in cfg:
    gb = G * Mb / (rex * 1.015)**2; q = qlaw(gb); M = rex**2 * q / G
    rts = Rthin(M)
    print(f"Mb={Mb:.0e} r_ex={rex} M={M:.3e} ({M/Mb:.0f} Mb); thin-wall roots R = {[round(x,1) for x in rts]}")
    print("   " + report(M, Rt, "at note's R"))
    for x in rts:
        if x > 0.5 * rex: print("   " + report(M, x, "thin root  "))
print("\n== same with the Kravtsov inventory (charge M = M_dom up to the 12.55 rhobar wall; r_ex from 1104/V)")
for fac in (1, 2):
    for Mb in (3e9, 3e10, 6e10, 1e11):
        h = Inv(Mb, fac); M = h.Mdom
        rts = [x for x in Rthin(M) if x > 0.5 * h.rex]
        line = f"x{fac} Mb={Mb:.0e} r_ex={h.rex:6.1f} M_dom={M:.3e}; thin roots {[round(x,1) for x in Rthin(M)]}"
        print(line)
        for x in rts: print("   " + report(M, x, "thin root  ") + f"  R/r_ex={x/h.rex:.2f}")
print("\n== N = 0 (no excitations): q_s = R H_d/s, needs q(R) >= q_s and H_d > 2 q U1'(q), R >= R_min")
for Mb, rex, Rmin in [(3e9, 250, 250), (1e11, 540, 540)]:
    gb = G * Mb / (rex * 1.015)**2; M = rex**2 * qlaw(gb) / G
    RR = np.linspace(Rmin, 3000, 200000); q = G * M / RR**2; Hd = B + U1n(q); qsR = RR * Hd / s
    ok = (q >= qsR) & (Hd > 2 * q * dU1(q))
    print(f"Mb={Mb:.0e} R>={Rmin}: admissible q_s in [{qsR[ok].min():.3f}, {qsR[ok].max():.3f}]" if ok.any() else "none",
          f"; stability alone needs q_s > {qsR[Hd > 2*q*dU1(q)].min():.3f}; saturation alone q_s <= {qsR[q>=qsR].max() if (q>=qsR).any() else float('nan'):.3f}")
