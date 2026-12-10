#!/usr/bin/env python3
"""1115 V -- GKR charge in the Milky Way bar region (exact axisymmetric law solve,
re-using the 1113 V solver). Outputs radial profiles used by the torque scripts.

Round part = shell average of rho_c over |z| > ZCUT (outside the in-plane layer);
layer = column of rho_c within |z| < ZCUT minus the round part over the same slab.
"""
import sys, pickle
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1113/V")
import v1113 as V

G, A0, PC2 = V.G, V.A0, V.PC2
ZCUT = 0.6

MODELS = {
    "BASE (Rd 2.6, bulge 1e10)": dict(),
    "D (McKee, Rd 2.0, bulge 1.5e10)": dict(Rd=2.0, Rd_thick=2.0, Mb=1.5e10),
    "E (Rd 2.4, Sthin 33, bulge 1.5e10)": dict(Rd=2.4, Rd_thick=2.4, Sthin=33.0, Mb=1.5e10),
    "F (Rd 2.2, bulge 2e10)": dict(Rd=2.2, Rd_thick=2.2, Mb=2.0e10),
}

def run(mod):
    g = V.Grid(*V.make_grid())
    m = dict(V.BASE); m.update(mod)
    rho, comps = V.density(g, m)
    Mtot = V.total_mass(g, rho)
    phi, bphi, chi, bchi, it = V.solve(g, rho, Mtot)
    gR_f, gZ_f, gRc, gZc = V.gradients(g, phi, *bphi)
    qR_f, qZ_f, qRc, qZc = V.gradients(g, chi, *bchi)
    one_R = np.ones((g.nr + 1, g.nz)); one_Z = np.ones((g.nr, g.nz + 1))
    A, b = V.assemble(g, one_R, one_Z, *bchi)
    rho_c = (A @ chi + b).reshape(g.nr, g.nz) / g.vol / (4 * np.pi * G)
    return g, m, rho, rho_c, gRc, qRc, gZc, qZc

def profiles(g, rho, rho_c, gRc, qRc):
    out = {}
    rr = np.arange(1.0, 12.01, 0.25)
    gb = np.interp(rr, g.rc, gRc[:, 0]); qq = np.interp(rr, g.rc, qRc[:, 0])
    out["r"] = rr; out["gb"] = gb; out["q"] = qq; out["g"] = gb + qq
    out["Vc"] = np.sqrt(rr * (gb + qq)); out["Vb"] = np.sqrt(rr * gb)
    # shell averages
    r3 = np.hypot(g.R, g.Z)
    rho_round = []; rho_sph = []; rho_b_sph = []
    for r in rr:
        sh = np.abs(r3 - r) < 0.125
        w = g.vol * sh
        rho_sph.append(np.sum(rho_c * w) / np.sum(w))
        rho_b_sph.append(np.sum(rho * w) / np.sum(w))
        sh2 = sh & (g.Z > ZCUT)
        w2 = g.vol * sh2
        rho_round.append(np.sum(rho_c * w2) / np.sum(w2))
    out["rho_sph"] = np.array(rho_sph); out["rho_round"] = np.array(rho_round)
    out["rho_b_sph"] = np.array(rho_b_sph)
    # layer column and baryon column at R
    jj = g.ze[1:] <= ZCUT + 1e-9
    Sc = np.array([2 * np.sum(V.interp_R(g, rho_c, R)[jj] * g.dz[jj]) for R in rr])
    Sb = np.array([2 * np.sum(V.interp_R(g, rho, R) * g.dz) for R in rr])
    out["Sigma_layer"] = Sc - np.array(rho_round) * 2 * ZCUT   # excess over round part
    out["Sigma_b"] = Sb
    out["rho_c_mid"] = np.array([np.interp(R, g.rc, rho_c[:, 0]) for R in rr])
    return out

if __name__ == "__main__":
    res = {}
    lines = []
    def P(s):
        print(s); lines.append(s)
    nfw = lambda r, r0=0.00854e9, rs=19.6: r0 / ((r / rs) * (1 + r / rs) ** 2)   # McMillan 2017
    for lab, mod in MODELS.items():
        g, m, rho, rho_c, gRc, qRc, gZc, qZc = run(mod)
        pr = profiles(g, rho, rho_c, gRc, qRc)
        res[lab] = pr
        P(f"== {lab}")
        P("  r    Vb    Vc   g/a0  nu   f_ph  rho_sph  rho_round  rho_NFW(McM17)  Sigma_b  Sigma_layer (nu-1)Sb  [rho Msun/pc3, Sigma Msun/pc2]")
        for k, r in enumerate(pr["r"]):
            if abs(r * 2 - round(r * 2)) > 1e-6 or r > 10:
                continue
            nu = pr["g"][k] / pr["gb"][k]
            P(f"  {r:4.1f} {pr['Vb'][k]:5.1f} {pr['Vc'][k]:5.1f} {pr['g'][k]/A0:5.2f} {nu:5.2f} {1-1/nu:5.2f}"
              f"  {pr['rho_sph'][k]/1e9:.4f}   {pr['rho_round'][k]/1e9:.4f}    {nfw(r)/1e9:.4f}"
              f"     {pr['Sigma_b'][k]/PC2:6.1f}  {pr['Sigma_layer'][k]/PC2:6.1f}  {(nu-1)*pr['Sigma_b'][k]/PC2:6.1f}")
    pickle.dump(res, open("mw_profiles.pkl", "wb"))
    open("out_mw_charge.txt", "w").write("\n".join(lines) + "\n")
