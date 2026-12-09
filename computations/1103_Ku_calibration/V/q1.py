"""Q1: K_sp per object (dSph at Jacobi radius, dIrr at 12.55 rhobar edge); convergence."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1103/V")
from prof import *
mode = sys.argv[1] if len(sys.argv) > 1 else "read"
Vh = float(sys.argv[2]) if len(sys.argv) > 2 else 200.0
fac = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
print(f"# mode={mode} Vh={Vh} jacobi_fac={fac}; K in Msun (km/s)^2/kpc; Vinf=sqrt(K/K1)")
print("# name type g rs R R/rs M(R)  Ksp Vinf(Ksp) [n=300, n=1000 check]")
for d in read_table():
    p = profile(d, mode)
    if p is None:
        print(d["name"], "no profile"); continue
    R = jacobi_R(p, d["rp"], Vh, fac) if d["type"] == "dSph" else edge_R(p)
    Ks = make_obj(p, R, 500).K_spont()
    Kc = make_obj(p, R, 1200).K_spont() if mode == "read" and Vh == 200 and fac == 2 else np.nan
    print(f"{d['name']:9s} {d['type']:4s} {p.g:5.2f} {p.rs:6.3f} {R:8.2f} {R/p.rs:7.2f} {p.M(R):.3e}  {Ks:.3e} {vinf(Ks):6.2f}  conv {vinf(Kc):6.2f}")
