#!/usr/bin/env python3
"""1113 V -- scan of Milky Way baryon models: GKR vertical force at the Sun.

Newtonian fields are linear in the components -> unit solves, then combine.
GKR field in the curl-free (scalar amplification) approximation
g = nu(|g_N|) g_N ; the exact axisymmetric solves of v1113.py give
K_z(exact) = (1.010-1.015) x K_z(algebraic): factor 1.01 applied.
"""
import itertools
import numpy as np
import scipy.sparse.linalg as spla
import v1113 as V

g = V.Grid(*V.make_grid())
R0, Z11 = 8.2, 1.1
j11 = np.argmin(np.abs(g.ze - Z11))
CURL = 1.01


def unit_fields(m):
    rho, comps = V.density(g, m)
    res = {}
    for k, r in comps.items():
        M = V.total_mass(g, r)
        phi, (ubR, ubZ) = V.solve(g, r, M, nonlinear=False)
        gR_f, gZ_f, gRc, gZc = V.gradients(g, phi, ubR, ubZ)
        # radial at midplane cell, radial at z=1.1 face (avg of cells), vertical at z=1.1 face
        gR0 = np.interp(R0, g.rc, gRc[:, 0])
        jc = np.argmin(np.abs(g.zc - Z11))
        gR11 = np.interp(R0, g.rc, gRc[:, jc])
        gZ11 = np.interp(R0, g.rc, gZ_f[:, j11])
        pr = V.interp_R(g, r, R0)
        S_all = 2 * np.sum(pr * g.dz) / V.PC2
        S_11 = 2 * np.sum(pr[g.ze[1:] <= Z11 + 1e-9] * g.dz[g.ze[1:] <= Z11 + 1e-9]) / V.PC2
        res[k] = np.array([gR0, gR11, gZ11, S_all, S_11])
    return res


Rds = [2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3]
U = {}
for Rd in Rds:
    m = dict(V.BASE); m.update(Rd=Rd, Rd_thick=Rd, Mb=1e10)
    U[Rd] = unit_fields(m)     # thin (28.4 local), thick (5.0), gas (13.7), bulge (1e10)

rows = []
for Rd, Ss, Sg, Mb, fthick in itertools.product(
        Rds, [30.4, 33.4, 36.4, 38.0], [12.1, 13.7, 15.3], [0.5, 1.0, 1.5, 2.0, 2.5], [0.12, 0.15, 0.25]):
    u = U[Rd]
    tot = (u["thin"] * Ss * (1 - fthick) / 28.4 + u["thick"] * Ss * fthick / 5.0
           + u["gas"] * Sg / 13.7 + u["bulge"] * Mb / 1.0)
    gR0, gR11, gZ11, S_all, S_11 = tot
    nu0 = V.nu_law(gR0)[0]
    Vb = np.sqrt(R0 * gR0); Vc = np.sqrt(R0 * gR0 * nu0)
    nu11 = V.nu_law(np.hypot(gR11, gZ11))[0]
    Kz = CURL * nu11 * gZ11 / (2 * np.pi * V.G) / V.PC2
    KN = gZ11 / (2 * np.pi * V.G) / V.PC2
    rows.append((Rd, Ss, Sg, Mb, fthick, Vb, Vc, nu0, S_all, S_11, KN, Kz))

rows = np.array(rows)
out = []
def P(s):
    print(s); out.append(s)

P(f"{len(rows)} models (Rd x Sigma* x Sigma_gas x M_bulge x thick fraction)")
for lo, hi in [(218, 240), (224, 234)]:
    sel = rows[(rows[:, 6] >= lo) & (rows[:, 6] <= hi)]
    P(f"\nV_c(R0) in [{lo},{hi}] km/s : {len(sel)} models")
    if len(sel) == 0:
        continue
    i = np.argmin(sel[:, 11]); j = np.argmax(sel[:, 11])
    P(f"  Kz/2piG(1.1): min {sel[i,11]:.1f}  median {np.median(sel[:,11]):.1f}  max {sel[j,11]:.1f}")
    hdr = "  Rd  Sig*  Sgas  Mb/1e10 fthick  Vb    Vc    nu0   Sb   Sb<1.1  KNz/2piG  Kz/2piG  sig(BR) sig(HF)"
    P(hdr)
    for k in [i, j]:
        r = sel[k]
        P(f"  {r[0]:.1f} {r[1]:5.1f} {r[2]:5.1f} {r[3]:5.1f} {r[4]:5.2f} {r[5]:6.1f} {r[6]:6.1f} {r[7]:5.3f} "
          f"{r[8]:5.1f} {r[9]:5.1f} {r[10]:7.1f} {r[11]:7.1f}  {(r[11]-68)/4:+.1f}  {(r[11]-74)/6:+.1f}")
    # Lowest Kz as a function of Rd
    for Rd in Rds:
        s2 = sel[sel[:, 0] == Rd]
        if len(s2):
            k = np.argmin(s2[:, 11])
            r = s2[k]
            P(f"   Rd={Rd}: min Kz {r[11]:.1f} (Sig* {r[1]}, gas {r[2]}, Mb {r[3]}, Vc {r[6]:.0f}, nu0 {r[7]:.3f}, KN {r[10]:.1f})")
for Ss, Sg in [(33.4, 13.7), (38.0, 13.7)]:
    sel = rows[(rows[:, 6] >= 218) & (rows[:, 6] <= 240) & (rows[:, 1] == Ss) & (rows[:, 2] == Sg)]
    k = np.argmin(sel[:, 11])
    P(f"\nSigma*={Ss}, gas={Sg}, V_c in [218,240]: {len(sel)} models, Kz min {sel[k,11]:.1f} "
      f"(Rd {sel[k,0]}, Mb {sel[k,3]}, fthick {sel[k,4]}, Vc {sel[k,6]:.0f}), median {np.median(sel[:,11]):.1f}")
# reference: Newtonian Kz needed so that nu*KN = 68+2*4 = 76
P("\nAll models (any V_c): min Kz = %.1f at Vc = %.1f" % (rows[:, 11].min(), rows[np.argmin(rows[:, 11]), 6]))
with open("/home/claude/gkr/dossier_1113/V/out_v1113_scan.txt", "w") as f:
    f.write("\n".join(out) + "\n")
