"""Q1/Q2: lambda(r) in the domain of an isolated galaxy, inherited charge (0.84 NFW) or law charge.
Energy of 1102/1103 (core.Obj), relaxed penalty D lam/(1+lam), u=0 at the wall, minimiser started at u=1.
usage: python3 q1.py [nfw|alt1|alt2] [Kfac list]
  nfw : charge = 0.84 NFW up to the wall rho_c = 12.55 rhobar
  alt1: law charge M = r^2 psi_ph/G inside r_ex (article value), inherited NFW density beyond, same wall
  alt3: law charge inside r_ex (article value), no charge beyond -> wall at r_ex(article)
  alt2: law charge inside r_exA (own value: whole domain inventory at the law), no charge beyond -> wall at r_exA
"""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1104/V")
from halo import *

K1 = np.pi * SIGS**2 / (2 * G)
KU = K1 * 16.5**2
REX_ART = {3e9: 250.0, 1e10: 255.0, 3e10: 260.0, 6e10: 360.0, 1e11: 495.0}   # article (1e10 interp., 6e10 ~ MW)


def build(h, mode, n=700):
    if mode == "nfw":
        R = h.Rw
    elif mode == "alt1":
        rex = REX_ART[h.Mb]
        R = max(h.Rw, rex * 1.0001)
        if h.rho_c(rex) < 12.55 * RHOBAR:   # inherited part already below the wall: wall where law density drops
            R = rex
    elif mode == "alt3":
        R = REX_ART[h.Mb]
    else:
        R = h.rex()[0]
    r = np.concatenate([[0.0], np.geomspace(1e-3, R, n)])
    if mode == "nfw":
        M = np.concatenate([[0.0], h.Mc(r[1:])])
        rho = h.rho_c(np.maximum(r, 1e-3))
    else:
        rex = REX_ART[h.Mb] if mode == "alt1" else R   # alt2/alt3: law charge up to the wall
        ML = np.concatenate([[0.0], h.Mlaw(r[1:])])
        rhoL = np.gradient(ML, r) / (4 * np.pi * np.maximum(r, 1e-3)**2)
        rhoL[0] = rhoL[1]
        inside = r <= rex
        M = np.where(inside, ML, ML[inside][-1] + h.Mc(r) - h.Mc(rex))
        rho = np.where(inside, rhoL, h.rho_c(np.maximum(r, 1e-3)))
    q = np.zeros_like(r); q[1:] = G * M[1:] / r[1:]**2
    return Obj(r, rho, q, f"{h.Mb:.0e}", relaxed=True), M


def lam_profile(o, K):
    f, u = o.minimise(K)
    uu = np.append(u, 0.0)
    return f, np.sin(np.pi * uu / 2)**2


def r_below(r, lam, thr):
    """outermost crossing below thr coming from the polarised interior."""
    i = np.where(lam >= thr)[0]
    if len(i) == 0:
        return 0.0
    j = i[-1]
    if j == len(r) - 1:
        return r[-1]
    return np.interp(thr, [lam[j + 1], lam[j]], [r[j + 1], r[j]])


MFAC = 1.0
if __name__ == "__main__":
    import halo
    if len(sys.argv) > 3:
        MFAC = float(sys.argv[3]); _M = halo.M200_of_Mb
        halo.M200_of_Mb = lambda Mb: MFAC * _M(Mb)
        globals()["Halo"] = halo.Halo
    mode = sys.argv[1] if len(sys.argv) > 1 else "nfw"
    kf = [float(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [1.0]
    print(f"# M200 x {MFAC}; mode={mode}; K_u = Kfac x {KU:.3e} Msun(km/s)^2/kpc (V_inf=16.5); relaxed penalty; u(R)=0")
    print("# Mb Kfac  R_wall  r_0.9  r_0.5  r_0.1  lam(100) lam(200) lam(300) lam(500)  rexA(own)  rex(art)  Ksp/K")
    for Mb in MBS:
        h = Halo(Mb)
        o, M = build(h, mode)
        Ks = o.K_spont()
        for k in kf:
            K = KU * k
            f, lam = lam_profile(o, K)
            r = o.r
            L = [np.interp(x, r, lam, right=0.0) for x in (100, 200, 300, 500)]
            r9, r5, r1 = (r_below(r, lam, t) for t in (0.9, 0.5, 0.1))
            Vf = (G * Mb * A0)**0.25
            print(f"{Mb:.0e} {k:4.2f} {r[-1]:7.1f} {r9:7.1f} {r5:7.1f} {r1:7.1f}  "
                  + " ".join(f"{x:.3f}" for x in L)
                  + f"  {h.rex()[0]:6.1f} {REX_ART[Mb]:6.1f}  {Ks / K:8.1f}  F={f / o.Fscale():.3e} lam_max={lam.max():.3f}", flush=True)
            np.save(f"lam_{mode}_{Mb:.0e}_{k:.2f}" + ("" if MFAC == 1.0 else f"_M{MFAC:g}") + ".npy", np.vstack([r, lam, o.q, o.rho]))
