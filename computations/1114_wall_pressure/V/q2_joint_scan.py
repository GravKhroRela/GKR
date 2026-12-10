"""Q2/Q3: joint equilibrium (q1_joint construction, BC u=0 at R=min(r_ex,R_wall)) over V, K_u, inventory.
Also energy released per unit charge mass (law state -> pocket), cf. 1110/1111 heat-sink issue."""
import sys, time
from lib1114 import *
from q2_scan import inventory

def total_energy(J):
    o = J.obj()
    f, _ = o.energy(J.u, J.K)
    selfN = -np.sum(o.c * o.q**2 / (2 * FOURPIG))
    dM = np.diff(J.Mr); rm = 0.5 * (J.r[1:] + J.r[:-1])
    a = J.ab
    cross = np.sum(dM * (-G * J.Mb / (rm + a)))          # Hernquist potential
    return f + selfN + cross

def run(V, K, fac, n=300):
    Mb = Mb_of_V(V); h, rex = inventory(Mb, fac)
    R = min(rex, h.Rw)
    J = Joint(Mb, h.a, h.Mc_tot, R, R, K=K, n=n, bc="fixed")
    J.solve_u(); E0 = total_energy(J)
    o0 = J.obj(); lam0 = np.sin(np.pi * np.append(J.u, 0) / 2)**2
    r09_0 = J.r[np.where(lam0 < 0.9)[0][0]] if (lam0 < 0.9).any() else np.nan
    J.run(nit=100)
    E1 = total_energy(J)
    d = J.diag()
    d.update(V=V, K=K, fac=fac, Mb=Mb, Mdom=h.Mc_tot, rex=rex, R=R, dE=(E0 - E1) / h.Mc_tot, r09_law=r09_0, J=J)
    return d

if __name__ == "__main__":
    facs = [1, 2, 4]
    print("fac  V   K/KU |  r_ex   R    r09(law) | r_edge  ln(R/r_edge)  bump  r_bump  qmax/a0  held | dE/M [(km/s)^2]  dE/(sig*^2)")
    for fac in facs:
        for K in [KU, KU / 5]:
            for V in [20, 30, 50, 75, 100, 150, 200, 300]:
                t0 = time.time()
                try:
                    d = run(V, K, fac)
                except Exception as e:
                    print(fac, V, K / KU, "fail", e); continue
                print(f"{fac:2d} {V:4d} {K/KU:4.1f} | {d['rex']:6.0f} {d['R']:5.0f} {d['r09_law']:7.1f} | {d['r_edge']:6.1f} {np.log(d['R']/d['r_edge']):6.2f} "
                      f"{d['bump']:6.2f} {d['r_bump']:6.1f} {d['qmax']:6.3f} {d['held']:5.2f} | {d['dE']:9.0f} {d['dE']/SIGS**2:7.3f}", flush=True)
