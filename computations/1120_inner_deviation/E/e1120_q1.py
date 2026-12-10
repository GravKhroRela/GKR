"""
1120 / E -- Q1: exact (non-local, axisymmetric) GKR field vs algebraic law in disc galaxies.
Reuses the verified axisymmetric solver of dossier 1113 (V/v1113.py):
    div( mu(|grad chi|) grad chi ) = 4 pi G rho_b,  q = grad chi,  mu = V'(q)/q
Midplane: g_exact = g_bR + q_R ; algebraic: g_alg = g_bR + V'^{-1}(g_bR).
"""
import sys, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1113/V")
import v1113 as S

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

g = S.Grid(*S.make_grid())

def model(Mdisc, Rd, hz, Mb=1.0, ab=0.5, fgas=0.0):
    # Sigma at R0 such that total disc mass = Mdisc
    R0 = 8.0
    S0 = Mdisc / (2 * np.pi * (Rd * 1e3) ** 2) * np.exp(-R0 / Rd)   # Msun/pc^2 at R0
    return dict(R0=R0, Sthin=S0, Rd=Rd, hthin=hz, Sthick=0.0, Rd_thick=Rd, hthick=1.0,
                Rg=2 * Rd, Rm=0.5, hg=0.1, Sgas=fgas * S0, Mb=Mb, ab=ab)

def run(label, m):
    rho, comps = S.density(g, m)
    Mtot = 2 * 2 * np.pi * np.sum(rho * g.vol)
    phi, bphi, chi, bchi, it = S.solve(g, rho, Mtot)
    gR_f, gZ_f, gRc, gZc = S.gradients(g, phi, *bphi)
    qR_f, qZ_f, qRc, qZc = S.gradients(g, chi, *bchi)
    gb = -gRc[:, 0]          # inward positive (phi increasing outward -> dphi/dR > 0)
    gb = np.abs(gRc[:, 0]); q = np.abs(qRc[:, 0])
    galg = gb + S.Vp_inv(gb)
    gex = gb + q
    Rd = m["Rd"]
    P(f"\n== {label}: Mtot={Mtot:.2e}, Rd={Rd}, hz={m['hthin']}, Mb={m['Mb']:.1e}, iters={it}")
    P("  R/Rd   g_b/a0   dlog g (exact - algebraic) [dex]   dlogV")
    for x in (0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12):
        i = np.argmin(abs(g.rc - x * Rd))
        d = np.log10(gex[i] / galg[i])
        P(f"  {x:5.2f}  {gb[i]/S.A0:7.3f}   {d:+.4f}   {d/2:+.4f}")
    return

run("HSB disc", model(5e10, 3.0, 0.3))
run("HSB disc thick", model(5e10, 3.0, 0.6))
run("LSB disc", model(5e9, 4.0, 0.3))
run("dwarf disc", model(5e8, 1.5, 0.2))
run("HSB + bulge", model(4e10, 3.0, 0.3, Mb=1e10, ab=0.5))
open("/home/claude/gkr/dossier_1120/E/out_e1120_q1.txt", "w").write("\n".join(out) + "\n")
