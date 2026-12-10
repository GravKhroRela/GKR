"""Q1 check of the 'bag pressure': total energy E(r_b) of the family 'law inside r_b + all the remaining inventory in a thin
shell at r_b', with u minimised on a fine grid (u=0 at R = 1.5 r_ex: the domain is larger than the charge).
dE/dr_b = 4 pi r_b^2 [P_u - P_c] -> the minimum gives the pocket radius, without any force construction."""
import sys
from lib1114 import *
from q2_scan import inventory
from q1_analytic import Vfun

def energy(J, h, rb, K, R, n):
    r = np.concatenate([[0.0], np.geomspace(0.05, R, n)])
    gb = np.zeros_like(r); gb[1:] = G * J.Mbar(r[1:]) / r[1:]**2
    Ml = np.zeros_like(r); Ml[1:] = r[1:]**2 * law_q(gb[1:]) / G
    Ml = np.minimum(np.maximum.accumulate(Ml), h.Mc_tot)
    M = np.where(r < rb, Ml, h.Mc_tot)
    rho = np.zeros_like(r); rc = np.diff(M) / (4 * np.pi / 3 * np.diff(r**3)); rho[1:] = rc; rho[0] = rc[0]
    q = np.zeros_like(r); q[1:] = G * M[1:] / r[1:]**2
    o = Obj(r, rho, q, "", True)
    f, u = o.minimise(K)
    selfN = -np.sum(o.c * q**2 / (2 * FOURPIG))
    rm = 0.5 * (r[1:] + r[:-1])
    cross = np.sum(np.diff(M) * (-G * J.Mb / (rm + J.ab)))
    return f + selfN + cross, u

if __name__ == "__main__":
    print("V fac K/KU | r_ex | r_b(min E)  bump=sqrt(r_ex/r_b) q_b/a0 | analytic r_b (rim balance)")
    for V, fac in [(100, 2), (200, 2), (50, 2)]:
        Mb = Mb_of_V(V); h, rex = inventory(Mb, fac); rex = min(rex, h.Rw)
        J = Joint(Mb, h.a, h.Mc_tot, rex, rex)
        for k in [1, 0.2, 0.01]:
            K = KU * k
            rA = np.sqrt(G * h.Mc_tot / (0.95 * A0)); rbs = np.geomspace(rA, 0.999 * rex, 30)
            Es = []
            for rb in rbs:
                E, u = energy(J, h, rb, K, 1.5 * rex, 900)
                Es.append(E)
            Es = np.array(Es); i = np.argmin(Es)
            rb = rbs[i]
            # analytic
            Md = h.Mc_tot
            f = lambda x: (Vfun(min(G*Md/x**2, .999*A0)) - Vfun(np.interp(x, J.r, np.maximum(J.Mr,0)) * G / x**2 if False else 0)) / FOURPIG
            print("   E(r_b)-Emin per Msun:", " ".join(f"{x:.0f}:{(e-Es.min())/h.Mc_tot:.0f}" for x, e in zip(rbs[::3], Es[::3])))
            print(f"{V:3d} {fac} {k:6.3f} | {rex:5.0f} | {rb:7.1f} {np.sqrt(rex/rb):5.2f} {G*Md/rb**2/A0:6.3f}  (E range {(Es.max()-Es.min())/Md:.0f} (km/s)^2 per Msun; edge-of-scan={i in (0, len(rbs)-1)})", flush=True)
