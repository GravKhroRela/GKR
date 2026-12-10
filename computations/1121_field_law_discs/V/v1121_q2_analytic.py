"""1121 V -- Q2/Q3 analytic tables: limits of the sheet formula, Freeman disc, bulge, central density."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
from v1121_core import *
out = []
def P(s=""): print(s, flush=True); out.append(s)
P(f"Sigma_M = a0/2piG = {SIG_M:.2f} Msun/pc^2")
P("\n[1] limits.  Delta_sheet(x,y) vs deep  -1/4 log10(1+y^2)  and Newton  -(1-(1+y^2)^-1/2)/(x ln10)")
P("     x        y   exact-sheet   deep-limit   newton-limit")
for x in (1e-3, 1e-2, 0.1, 1, 10, 30):
    for y in (0.3, 1, 3, 10):
        d = delta_sheet_xy(x, y)
        P(f"  {x:7.3g} {y:6.2f}   {float(d):+.4f}     {-0.25*np.log10(1+y*y):+.4f}     {-(1-(1+y*y)**-0.5)/(x*np.log(10)):+.4f}")
P("\n  regime is set by |W0|/a0 = sqrt(x^2 + Y^2), Y = Sigma/Sigma_M = x*y (not by x alone):")
for x, Y in ((0.05, 2), (0.05, 8), (0.3, 8)):
    P(f"   x={x}, Y={Y}: y={Y/x:.1f}  sheet {float(delta_sheet_xy(x, Y/x)):+.3f}  deep-limit {-0.25*np.log10(1+(Y/x)**2):+.3f}")

P("\n[2] exponential thin disc: y depends on R/Rd only;  x = (Sigma0/Sigma_M) u B(u), u = R/2Rd")
rr = np.array([0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 6])
xx, yy = freeman_xy(rr, 1.0)
P("   R/Rd  " + " ".join(f"{r:7.2f}" for r in rr))
P("   uB(u) " + " ".join(f"{v:7.4f}" for v in xx))
P("   y     " + " ".join(f"{v:7.2f}" for v in yy))
P("   small-u: y ~ 1/[u(ln(2/u) - gamma - 1/2)] (log-divergent g_bR/R); large u: y ~ e^{-2u}*2u (Kepler) -> 0")
P("\n   Delta_sheet(R/Rd ; Sigma0/Sigma_M), pure exponential disc (no gas, no bulge)")
P("   S0/SM " + " ".join(f"{r:7.2f}" for r in rr))
for s0 in (0.05, 0.1, 0.3, 1, 3, 8):
    x, y = freeman_xy(rr, s0)
    P(f"  {s0:5.2f}  " + " ".join(f"{float(v):+7.3f}" for v in delta_sheet_xy(x, y)))
P("   (x at R=2.2Rd = peak of g_b... : x_peak/(S0/SM) = %.3f)" % (freeman_xy(np.array([1.6]), 1)[0][0]))

P("\n[3] bulge: Hernquist M_b = B/D * M_disc, a = 0.15 Rd, spherical => no jump at the plane; enters g_bR only")
Rd = 1.0
def gbul(r, BD, a=0.15):
    M = BD * 2 * np.pi          # in units Sigma0*Rd^2 (2piG Sigma0 = 1)
    return M / (2 * np.pi) * 1 / (r + a) ** 2   # G M/(r+a)^2 with G Sigma0 = 1/2pi
P("   S0/SM=8 (HSB) and 1 (Freeman):")
for s0 in (8, 1):
    for BD in (0, 0.1, 0.3, 1.0):
        u = rr / 2
        gd = u * freeman_B(u)              # in units of 2piG Sigma0
        gb = gd + gbul(rr, BD)
        Sig = np.exp(-rr)
        y = Sig / gb; x = s0 * gb
        P(f"   S0/SM={s0} B/D={BD:3.1f}  y: " + " ".join(f"{v:6.2f}" for v in y[[1,4,6,8]]) +
          " | Delta: " + " ".join(f"{float(v):+.3f}" for v in delta_sheet_xy(x, y)[[1,4,6,8]]) + "   (R/Rd=0.1,0.5,1,2)")

P("\n[4] central limit (R->0, pure disc): Delta_sheet -> log10[nu(2piG Sigma0)/nu(g_bR)] -> -inf ~ (1/2)log10(g_bR/a0)")
P("    i.e. sheet: V^2/R^2 -> nu(2 pi G Sigma0) (V_b/R)^2 finite (solid body, V ∝ R),")
P("         local law: V ∝ R^(3/4) (deep) -- the inner shape differs; the exact solver includes (rot A)_R ∝ R as well.")

P("\n[5] central dynamical surface density (axis theorem, D): Sigma_D^0 = Sigma_M * S(Sigma_b^0/Sigma_M), S(Y)=int_0^Y nu")
P("     Y        S(Y)     S/Y   S/(2 sqrt Y)   Y*nu(Y) (=g_z(0+)/2piG/SM)")
for Y in (0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100):
    S = S_central(Y)
    P(f"  {Y:7.2f}  {S:8.3f}  {S/Y:6.3f}   {S/(2*np.sqrt(Y)):6.3f}       {Y*float(nu(A0*Y)):8.3f}")
P("   high Y: S - Y - ln Y  -> " + " ".join(f"{S_central(Y)-Y-np.log(Y):.3f}" for Y in (10, 30, 100)))
P("   MOND (Milgrom 2016) with nu_MOND = [1+(1+4/y)^1/2]/2 (a0 MOND), for comparison:")
for Y in (0.1, 1, 10):
    Sm = Y/2 + np.sqrt(Y)*np.sqrt(1+Y/4) + 2*np.arcsinh(np.sqrt(Y)/2)
    P(f"     Y={Y:5.1f}: S_MOND={Sm:.3f}  S_GKR={S_central(Y):.3f}  (same Y units; a0 differs: 1.132 vs ~1.2e-10 shifts Sigma_M by 6%)")
open("/home/claude/gkr/dossier_1121/V/out_q2_analytic.txt", "w").write("\n".join(out) + "\n")
