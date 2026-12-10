"""Q1: is the force-balanced pocket (alternating construction) an energy minimum?
Take the converged joint state, compress the charge beyond 0.5 r_edge homologously toward 0.5 r_edge by a factor s,
re-minimise u (same grid, u=0 at R), and compare total energies (article functional, as in 1110/V)."""
from lib1114 import *
from q2_scan import inventory
from q2_joint_scan import total_energy

for V, fac, k in [(100, 2, 1.0), (100, 2, 0.2), (100, 2, 0.01), (200, 2, 1.0), (200, 2, 0.01), (50, 2, 1.0)]:
    Mb = Mb_of_V(V); h, rex = inventory(Mb, fac); R = min(rex, h.Rw)
    J = Joint(Mb, h.a, h.Mc_tot, R, R, K=KU * k, n=600, bc="fixed"); J.run(nit=150)
    E0 = total_energy(J); re = J.diag()["r_edge"]; M0 = J.Mr.copy(); r = J.r
    out = []
    for s in [1.0, 0.97, 0.9, 0.8, 0.65, 0.5]:
        rc = 0.5 * re
        # map: radius x > rc -> rc + s (x - rc)  (charge beyond rc pushed inward)
        rmap = np.where(r > rc, rc + s * (r - rc), r)
        J.Mr = np.interp(r, rmap, M0, right=M0[-1])
        J.Mr = np.minimum(J.Mr, np.where(r > 0, 0.999 * A0 * r**2 / G, 0))  # area law cap
        J.Mr = np.maximum.accumulate(J.Mr)
        J.u = None; J.solve_u()
        out.append((s, (total_energy(J) - E0) / h.Mc_tot, G * J.Mr[-1] / (rc + s * (re - rc))**2 / A0))
    print(f"V={V} fac={fac} K/KU={k}: r_edge={re:.1f}  dE/M [(km/s)^2] for s=" + "  ".join(f"{s:.2f}:{d:+.0f}" for s, d, _ in out), flush=True)
