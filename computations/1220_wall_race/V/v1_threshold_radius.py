"""1220 / V - Q1(a): how fast do the threshold radii (birth / coexistence / return) move outward as the Milky Way
halo grows?  Inherited NFW halo, Dutton & Maccio 2014 c200(M,z), Fakhouri+2010 mean and median accretion histories
integrated back from M200(0) = 1.0 / 1.2 / 1.5e12.  Thresholds scale as PI0 ~ H(z)^2 (relaxed clock, article),
with or without the charge cost of the host field q = G M_c(<r)/r^2 (all inherited charge labelled).
Also: growth of r_ex itself by accretion (rule 3', label at crossing) and the static-halo (pseudo-evolution) part.
"""
import numpy as np
from scipy.optimize import brentq
from lib1220 import *

KMS = 1 / 1.0227          # kpc/Gyr -> km/s


def r_threshold(halo, z, kind, cost):
    """outermost radius where the inherited charge density equals the threshold."""
    def f(r):
        rc = halo.rho_c(r)
        q = G * halo.M_c(r) / r**2 if cost else 0.0
        th = {"birth": rho_birth, "coex": rho_coex, "ret": rho_ret}[kind](q, z)
        return np.log(rc / th)
    rr = np.geomspace(5, 20 * halo.R200, 600)
    vals = np.array([f(r) for r in rr])
    idx = np.where((vals[:-1] > 0) & (vals[1:] <= 0))[0]
    if len(idx) == 0:
        return np.nan
    i = idx[-1]
    return brentq(f, rr[i], rr[i + 1])


zs = np.array([0.0, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0])
ts = np.array([lookback_t(z) for z in zs])
print("lookback times (Gyr):", " ".join(f"{t:.2f}" for t in ts))
summary = []
for M0 in [1.0e12, 1.2e12, 1.5e12]:
    for kind_acc in ["mean", "median"]:
        Ms = mah(M0, zs, kind_acc)
        print(f"\n=== M200(0) = {M0:.1e}, Fakhouri {kind_acc} history: M200(z=1) = {Ms[6]:.2e}, M200(z=3) = {Ms[-1]:.2e} ===")
        print("   z    t_lb   M200      c    R200 |  R_birth  R_coex  R_ret (no cost) |  R_birth  R_coex  R_ret (with host-field cost)")
        R = {}
        for i, z in enumerate(zs):
            H = NFW(Ms[i], z)
            row = [r_threshold(H, z, k, c) for c in (False, True) for k in ("birth", "coex", "ret")]
            R[z] = row
            print(f" {z:4.2f} {ts[i]:6.2f} {Ms[i]:.2e} {H.c:5.2f} {H.R200:6.1f} | " +
                  "  ".join(f"{x:7.1f}" for x in row[:3]) + "  | " + "  ".join(f"{x:7.1f}" for x in row[3:]))
        # velocities dR/dt (outward positive) at z = 0 (between z = 0 and 0.1) and averaged z = 3 -> 0, z = 1 -> 0
        arr = np.array([R[z] for z in zs])
        v_now = (arr[0] - arr[2]) / (ts[2] - ts[0]) * KMS
        v_1 = (arr[0] - arr[6]) / (ts[6] - ts[0]) * KMS
        v_3 = (arr[0] - arr[-1]) / (ts[-1] - ts[0]) * KMS
        lab = ["birth", "coex", "ret", "birth+c", "coex+c", "ret+c"]
        print("  dR/dt (km/s): " + "; ".join(f"{l}: now {a:5.1f}, <z<1> {b:5.1f}, <z<3> {c:5.1f}" for l, a, b, c in zip(lab, v_now, v_1, v_3)))
        summary.append((M0, kind_acc, v_now, v_1, v_3, arr[0]))

print("\n=== summary: range of outward speeds of the threshold radii (km/s), all halos and histories ===")
V = np.array([s[2] for s in summary]); V1 = np.array([s[3] for s in summary]); V3 = np.array([s[4] for s in summary]); R0 = np.array([s[5] for s in summary])
for j, l in enumerate(["birth", "coex", "ret", "birth+cost", "coex+cost", "ret+cost"]):
    print(f"  {l:11s}: R(z=0) = {np.nanmin(R0[:,j]):5.0f}-{np.nanmax(R0[:,j]):5.0f} kpc; dR/dt now {np.nanmin(V[:,j]):5.1f}-{np.nanmax(V[:,j]):5.1f}, "
          f"mean z<1 {np.nanmin(V1[:,j]):5.1f}-{np.nanmax(V1[:,j]):5.1f}, mean z<3 {np.nanmin(V3[:,j]):5.1f}-{np.nanmax(V3[:,j]):5.1f}")

print("\n=== static halo today (pseudo-evolution only: threshold ~ H^2 falls, halo frozen) ===")
for M0 in [1.0e12, 1.2e12, 1.5e12]:
    H = NFW(M0, 0.0)
    for k in ["birth", "coex", "ret"]:
        r0 = r_threshold(H, 0.0, k, False)
        # threshold at z=-dz equivalent: use E^2(t) evolution: dlnE^2/dt = 2 Hdot/H = -2 H0 (1+q0) E... evaluate numerically
        dz = 0.01; r1 = r_threshold(H, dz, k, False)
        dt = lookback_t(dz)
        print(f"  M200={M0:.1e} {k:5s}: R={r0:6.1f} kpc, dR/dt (halo frozen) = {(r0-r1)/dt*KMS:5.1f} km/s, local slope dln rho/dln r = "
              f"{np.log(H.rho(1.01*r0)/H.rho(r0))/np.log(1.01):.2f}")

print("\n=== growth of r_ex by accretion of labelled charge (rule 3', label at crossing), MW ===")
g = SAMPLE[2]
dMdr = 4 * np.pi * g.rex**2 * g.rho_law(g.rex)
for M0 in [1.0e12, 1.2e12, 1.5e12]:
    for k in ["median", "mean"]:
        Md = (1 - FB) * Mdot_F10(M0, 0.0, k)
        print(f"  M200={M0:.1e} {k:6s}: charge accretion {Md:.2e} Msun/Gyr -> dr_ex/dt = {Md/dMdr:.1f} kpc/Gyr = {Md/dMdr*KMS:.1f} km/s")
