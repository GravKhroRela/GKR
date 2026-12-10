"""Q3 check: smooth polarised start u0 = 1-(r/R)^4 (resolution-independent energy), path and descent."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1107/V")
from q3 import *
for n, V, rc, D, Mb, ab in [("Draco", np.sqrt(3) * 9.55, 0.221, 76.0, 0, 1), ("LMC rc1 D50", 92.0, 1.0, 50.0, 3.3e9, 1.5)]:
    R = D * V / (np.sqrt(2) * VH)
    for Nr, Nm in ((90, 18), (140, 28)):
        b = Ball(iso(V, rc, Mb, ab), VH**2 / D, R, Nr, Nm)
        u0 = (1 - (b.r / R)**4)[:, None] * np.ones((1, Nm))
        Ep = [b.energy(((1 - t) * u0).ravel())[0] / (K_U * R) for t in np.linspace(0, 1, 6)]
        f, u = b.minimise(u0)
        print(f"{n:12s} N={Nr}x{Nm}: E(t)/(K_u R) = {np.round(Ep, 3)}  final <w>={b.wmean(u):.1e}  s_trap={trap_factor(b, u0):.0f}")
