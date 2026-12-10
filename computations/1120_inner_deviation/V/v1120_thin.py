"""1120 V -- analytic sheet formula vs exact solver.
In the plane of a thin disc, q_R is continuous (q irrotational) and |q| = V'^-1(|W|) with
W_z(0+) = -2 pi G Sigma_b (1113).  Neglecting (curl A)_R just above the sheet:
    g_R = g_bR * nu(|W0|),  |W0| = sqrt(g_bR^2 + (2 pi G Sigma_disc)^2),
whereas the algebraic law gives g_bR * nu(g_bR).  delta_sheet = log10[nu(|W0|)/nu(g_bR)] <= 0.
Exact for a razor-thin Kuzmin disc (|g_b| function of Phi_b off the plane)."""
import numpy as np
from v1120_solver import *
def nu(x): x = np.maximum(x, 1e-30); return 1 + Vp_inv(x) / x
def delta_sheet(gbR, Sig_Msun_pc2):
    W = np.hypot(gbR, 2 * np.pi * G * Sig_Msun_pc2 * PC2)
    return np.log10(nu(W) / nu(gbR))
if __name__ == "__main__":
    out = []
    def P(s): print(s, flush=True); out.append(s)
    g = Grid(3.0, 1.0)
    def mn_rho(M, a, b):
        R, Z = g.R, g.Z; zb = np.sqrt(Z**2 + b**2)
        return b**2*M/(4*np.pi)*(a*R**2+(a+3*zb)*(a+zb)**2)/((R**2+(a+zb)**2)**2.5*zb**3)
    cases = []
    for M in (5e10, 3e9):
        rho = mn_rho(M, 3.0, 0.03); rho *= M / total_mass(g, rho)
        S = M * 3.0 / (2*np.pi*(g.rc**2+9.0)**1.5) / PC2
        cases.append((f"Kuzmin-like MN b/a=0.01 M={M:.0e}", rho, S))
    Rd = 3.0
    for S0, h, gas, lab in ((1000, .1, 10, "HSB"), (140, .1, 10, "Freeman"), (30, .1, 6, "LSB"), (30, .2, 6, "LSB thick"), (10, .15, 8, "dwarf")):
        comps = [dict(kind="exp", S0=S0, Rd=Rd, hz=h*Rd), dict(kind="exp", S0=gas, Rd=2*Rd, hz=.1*Rd, Rhole=.5*Rd)]
        rho = density(g, comps)
        S = S0*np.exp(-g.rc/Rd) + gas*np.exp(-g.rc/(2*Rd))*np.exp(-.5*Rd/np.maximum(g.rc,1e-3))
        cases.append((f"{lab} S0={S0} h={h}Rd", rho, S))
    for lab, rho, S in cases:
        sol = solve(g, rho, it_max=200, tol=1e-7)
        gb, qR, qa, _ = midplane(g, sol)
        dex = np.log10((gb+qR)/(gb+qa)); dth = delta_sheet(gb, S); x = g.rc/3.0
        P(f"== {lab}")
        P("   r/Rd: " + " ".join(f"{v:7.2f}" for v in (0.1,0.25,0.5,1,1.5,2,3,4,6)))
        idx = [np.argmin(abs(x-v)) for v in (0.1,0.25,0.5,1,1.5,2,3,4,6)]
        P("   exact " + " ".join(f"{dex[i]:+.4f}" for i in idx))
        P("   sheet " + " ".join(f"{dth[i]:+.4f}" for i in idx))
        k = (x>=0.2)&(x<=2); P(f"   mean 0.2-2Rd: exact {dex[k].mean():+.4f}  sheet {dth[k].mean():+.4f}  ratio {dex[k].mean()/dth[k].mean():.2f}")
    open("out_thin.txt","w").write("\n".join(out)+"\n")
