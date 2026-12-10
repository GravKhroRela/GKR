"""1120 V -- Q1: exact axisymmetric GKR field vs algebraic law for SPARC-like discs.
delta(r) = log10[ g_exact / g_alg ] at the midplane, g_alg = g_bR + V'^-1(g_bR)  (what the
RAR compares: g_obs vs g_bar = V_b^2/R in the plane).  Scale-free: depends on Sigma0/(a0/2piG),
h/R_d, bulge.  R_d = 3 kpc throughout."""
import numpy as np, sys, time
from v1120_solver import *
Rd = 3.0
fine = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
only = sys.argv[2] if len(sys.argv) > 2 else None
S_a0 = A0 / (2 * np.pi * G) / PC2
def disc(S0, hz, gas=0.0, Rg=2.0, hg=0.1):
    c = [dict(kind="exp", S0=S0, Rd=Rd, hz=hz * Rd)]
    if gas > 0:
        c.append(dict(kind="exp", S0=gas, Rd=Rg * Rd, hz=hg * Rd, Rhole=0.5 * Rd))
    return c
MODELS = {
 "HSB  S0=1000 h=0.1Rd gas10":            disc(1000, 0.10, 10),
 "HSB  S0=1000 h=0.2Rd gas10 (thick)":    disc(1000, 0.20, 10),
 "HSB  S0=1000 h=0.03Rd (thin)":          disc(1000, 0.03, 10),
 "HSB+bulge B/D=0.3 a=0.15Rd":            disc(1000, 0.10, 10) + [dict(kind="hern", M=0.3*2*np.pi*1000*PC2*Rd**2, a=0.15*Rd)],
 "HSB+bulge B/D=1 a=0.15Rd":              disc(1000, 0.10, 10) + [dict(kind="hern", M=1.0*2*np.pi*1000*PC2*Rd**2, a=0.15*Rd)],
 "Freeman S0=140 h=0.1Rd gas10":          disc(140, 0.10, 10),
 "LSB  S0=30 h=0.1Rd gas6":               disc(30, 0.10, 6),
 "LSB  S0=30 h=0.2Rd gas6 (thick)":       disc(30, 0.20, 6),
 "dwarf S0=10 gas8 (gas-dominated)":      disc(10, 0.15, 8),
}
out = []
def P(s): print(s, flush=True); out.append(s)
P(f"fine={fine}  a0/2piG = {S_a0:.1f} Msun/pc2 ; R_d = {Rd} kpc")
xs = [0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0]
g = Grid(Rd, fine)
for lab, comps in MODELS.items():
    if only and only not in lab: continue
    t = time.time()
    rho = density(g, comps); sol = solve(g, rho, it_max=200, tol=1e-7)
    gb, qR, qa, gbz = midplane(g, sol)
    gex = gb + qR; gal = gb + qa
    d = np.log10(gex / gal)
    x = g.rc / Rd
    V = np.sqrt(g.rc * gex)
    # turnover radius: where V reaches 0.9 of its max within 8 Rd
    m8 = x < 8
    Rt = x[m8][np.argmax(V[m8] >= 0.9 * V[m8].max())]
    def mean(a, b): k = (x >= a) & (x <= b); return d[k].mean()
    P(f"\n== {lab}  [M_b={sol['M']:.2e}, it={len(sol['hist'])}, res={sol['hist'][-1][1]:.1e}, {time.time()-t:.0f}s]"
      f"  R_turn(0.9 Vmax)={Rt:.2f} Rd")
    P("   r/Rd   g_b/a0   g_alg/a0   delta(dex)")
    for xx in xs:
        i = np.argmin(abs(x - xx))
        P(f"   {x[i]:5.2f}  {gb[i]/A0:7.3f}  {gal[i]/A0:7.3f}   {d[i]:+.4f}")
    inn = mean(0.2, min(Rt, 2.0)); inn2 = mean(0.2, 2.0); outr = mean(3.0, 6.0); far = mean(6.0, 8.0)
    P(f"   <delta> inner(0.2-R_turn)={inn:+.4f}  inner(0.2-2Rd)={inn2:+.4f}  outer(3-6Rd)={outr:+.4f}"
      f"  (6-8Rd)={far:+.4f}  ->  inner-outer = {inn2-outr:+.4f} dex ; min delta(r<2Rd) = {d[(x>0.1)&(x<2)].min():+.4f}")
open(f"out_q1_f{fine:g}{'_'+only.split()[0] if only else ''}.txt", "w").write("\n".join(out) + "\n")
