"""Global vs spontaneous: F_min over several starts around K_spont; plateau-branch K."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1102/V")
from core import *
from sparc import make, table
T = table()
objs = [cored_iso(16.5, 0.193, jacobi(16.5, 0.193, 58.0), name="Draco"),
        cored_iso(np.sqrt(3)*9.0, 0.406, wall_radius(np.sqrt(3)*9.0, 0.406), name="LeoA"),
        make("NGC3198", T["NGC3198"]), make("NGC2841", T["NGC2841"])]
for o in objs:
    Ks = o.K_spont(); Kp = o.K_plateau(Ks)
    line = f"{o.name:10s} Ks={Ks:.3e} Kpl/Ks={Kp/Ks:.3f}"
    for f in (0.95, 0.99, 1.01, 1.05):
        line += f" | {f}: Fmin/sc={o.Fmin_multi(f*Ks):+.1e}"
    print(line, flush=True)
