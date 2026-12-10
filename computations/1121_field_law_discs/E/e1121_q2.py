"""
1121 / E -- Q2: closed forms and calibration of the sheet formula.
(a) Exponential thin disc: Y(R/Rd) = 2 pi G Sigma / g_bR depends on shape only:
      u = R/(2Rd),  g_bR = 4 pi G Sigma0 Rd u^2 [I0K0 - I1K1] / R,
      Y = exp(-2u) / (u [I0K0 - I1K1]).
(b) Sheet formula delta_sheet = log10[nu(g sqrt(1+Y^2)) / nu(g)]; deep MOND -> -1/4 log10(1+Y^2).
(c) Calibration c = Delta_exact/delta_sheet with the axisymmetric solver of 1113 (validated in 1120).
"""
import sys, numpy as np
from scipy.special import i0, i1, k0, k1
sys.path.insert(0, "/home/claude/gkr/dossier_1113/V")
import v1113 as S
G, A0 = S.G, S.A0
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

def nu(x):
    x = np.atleast_1d(np.asarray(x, float))
    return 1 + S.Vp_inv(x) / x

def Yexp(xr):
    u = xr / 2
    return np.exp(-2 * u) / (u * (i0(u) * k0(u) - i1(u) * k1(u)))

P("(a) exponential thin disc: Y = 2piG Sigma / g_bR (shape only)")
for xr in (0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6):
    Y = Yexp(xr); P(f"  R/Rd={xr:5.2f}  Y={Y:8.3f}  deep-MOND delta=-1/4 log(1+Y^2) = {-0.25*np.log10(1+Y**2):+.4f}")

g = S.Grid(*S.make_grid())
def model(Mdisc, Rd, hz, Mb=1.0, ab=0.5):
    R0 = 8.0
    S0 = Mdisc / (2 * np.pi * (Rd * 1e3) ** 2) * np.exp(-R0 / Rd)
    return dict(R0=R0, Sthin=S0, Rd=Rd, hthin=hz, Sthick=0.0, Rd_thick=Rd, hthick=1.0,
                Rg=2 * Rd, Rm=0.5, hg=0.1, Sgas=0.0, Mb=Mb, ab=ab)

P("\n(c) calibration c = Delta_exact / delta_sheet   (Sigma = column of the thin disc only)")
rows = []
for (M, Rd, hz, Mb) in [(1e11, 3.0, 0.3, 1.0), (5e10, 3.0, 0.3, 1.0), (1e10, 3.0, 0.3, 1.0), (5e9, 4.0, 0.3, 1.0),
                        (1e9, 2.0, 0.2, 1.0), (5e8, 1.5, 0.2, 1.0), (4e10, 3.0, 0.3, 1e10), (3e10, 3.0, 0.3, 2e10)]:
    m = model(M, Rd, hz, Mb)
    rho, comps = S.density(g, m)
    Mtot = 2 * 2 * np.pi * np.sum(rho * g.vol)
    phi, bphi, chi, bchi, it = S.solve(g, rho, Mtot)
    _, _, gRc, _ = S.gradients(g, phi, *bphi); _, _, qRc, _ = S.gradients(g, chi, *bchi)
    gb = np.abs(gRc[:, 0]); q = np.abs(qRc[:, 0])
    Sig = M / (2 * np.pi * Rd**2) * np.exp(-g.rc / Rd)      # Msun/kpc^2, disc column
    P(f"  M={M:.0e} Rd={Rd} hz={hz} Mb={Mb:.0e} (iters {it})")
    for xr in (0.25, 0.5, 1, 1.5, 2, 3):
        i = np.argmin(abs(g.rc - xr * Rd))
        dex = np.log10((gb[i] + q[i]) / (gb[i] * nu(gb[i])[0]))
        W0 = np.hypot(gb[i], 2 * np.pi * G * Sig[i])
        dsh = np.log10(nu(W0)[0] / nu(gb[i])[0])
        c = dex / dsh if abs(dsh) > 1e-4 else np.nan
        rows.append((M, Rd, Mb, xr, gb[i] / A0, 2 * np.pi * G * Sig[i] / gb[i], dex, dsh, c))
        P(f"    R/Rd={xr:4.2f}  x={gb[i]/A0:7.3f}  Y={2*np.pi*G*Sig[i]/gb[i]:6.2f}  exact={dex:+.4f}  sheet={dsh:+.4f}  c={c:.2f}")
np.save("/home/claude/gkr/dossier_1121/E/calib_rows.npy", np.array(rows))
open("/home/claude/gkr/dossier_1121/E/out_e1121_q2.txt", "w").write("\n".join(out) + "\n")
