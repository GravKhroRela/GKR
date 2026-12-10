"""Q2/Q4(a): pocket profiles vs SPARC extents and Mistele+2024 lensing V_c.
Joint equilibrium (BC u=0 at min(r_ex, R_wall)); K = K_u x {1, 1/5, 1/25, 1/100, 1/1000}; inventory x{1,2,4}."""
import pickle, time
from lib1114 import *
from q2_scan import inventory
from sparc_extent import load

def profile(V, K, fac, n=300):
    Mb = Mb_of_V(V); h, rex = inventory(Mb, fac)
    R = min(rex, h.Rw)
    J = Joint(Mb, h.a, h.Mc_tot, R, R, K=K, n=n, bc="fixed")
    J.run(nit=100)
    rg = np.geomspace(0.3, 3000, 700)
    Mc = np.interp(rg, J.r, J.Mr, right=J.Mr[-1])
    Vc = np.sqrt(G * (Mc + J.Mbar(rg)) / rg)
    gb = G * J.Mbar(rg) / rg**2
    Ml = np.minimum(rg**2 * law_q(gb) / G, h.Mc_tot)          # law up to r_ex (sharp exhaustion)
    Vl = np.sqrt(G * (Ml + J.Mbar(rg)) / rg)
    ratio = Vc / Vl
    on11 = rg[np.where(ratio > 1.1)[0][0]] if (ratio > 1.1).any() else np.inf
    on05 = rg[np.where(ratio > 1.05)[0][0]] if (ratio > 1.05).any() else np.inf
    return dict(V=V, K=K, fac=fac, rg=rg, Vc=Vc, Vl=Vl, ratio=ratio, on11=on11, on05=on05,
                bump=ratio.max(), rbump=rg[np.argmax(ratio)], pol=J.u.max() > 0.01, rex=rex)

if __name__ == "__main__":
    Ks = [1, 1/5, 1/25, 1/100, 1/1000]
    Vs = [20, 30, 50, 75, 100, 130, 150, 175, 210, 255]
    res = {}
    print("fac  K/KU    V  pol  r(>5%)  r(>10%)  bump  r_bump   (kpc)")
    for fac in [1, 2, 4]:
        for k in Ks:
            for V in Vs:
                p = profile(V, KU * k, fac)
                res[(fac, k, V)] = p
                print(f"{fac:2d} {k:7.4f} {V:4d} {int(p['pol'])}  {p['on05']:7.1f} {p['on11']:7.1f} {p['bump']:6.2f} {p['rbump']:7.1f}", flush=True)
    pickle.dump(res, open("q2_obs.pkl", "wb"))
