"""Q3 supplement: (i) ratio of rotor-cost differences to gradient scale K_u R;
(ii) separable-cost reading (pointwise barrier) - trap factor; (iii) Hardy check of plateau core."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1107/V")
from q3 import *
class BallSep(Ball):
    def cost(self, w):
        a, b = U1(self.qs) / FPG, U1(self.qh * np.ones_like(self.qs)) / FPG
        B = (self.qs**2 + self.qh**2) / (2 * FPG)
        return w * a + (1 - w) * b + B * w * (1 - w), a - b + B * (1 - 2 * w)
cases = [("Draco", np.sqrt(3) * 9.55, 0.221, 76.0, 0, 1), ("Fornax", np.sqrt(3) * 11.4, 0.71, 147.0, 0, 1),
         ("Carina", np.sqrt(3) * 6.6, 0.25, 107.0, 0, 1), ("LMC rc1 D50", 92.0, 1.0, 50.0, 3.3e9, 1.5),
         ("LMC rc3 D100", 92.0, 3.0, 100.0, 3.3e9, 1.5)]
print("# name  R  Q=|int V (C(w=1)-C(w=0))|/(K_u R)  Qmax_core=max_r (pi^2/2) r^2 C_w(1)/(2K_u) [Hardy needs >1/4]  s_trap(joint) s_trap(separable)")
for n, V, rc, D, Mb, ab in cases:
    R = D * V / (np.sqrt(2) * VH); qh = VH**2 / D
    b = Ball(iso(V, rc, Mb, ab), qh, R)
    c1, cw1 = b.cost(np.ones((b.Nr, b.Nm))); c0, _ = b.cost(np.zeros((b.Nr, b.Nm)))
    Q = abs(np.sum(b.V * (c1 - c0))) / (K_U * R)
    rr = b.r[:, None] * np.ones((1, b.Nm))
    H = np.max(np.pi**2 / 2 * rr**2 * cw1 / (2 * K_U))
    u1 = np.ones((b.Nr, b.Nm))
    sj = trap_factor(b, u1)
    bs = BallSep(iso(V, rc, Mb, ab), qh, R)
    ss = trap_factor(bs, u1)
    print(f"  {n:13s} R={R:5.2f}  Q={Q:.2e}  Hardy_core={H:.2e}  s_trap joint={sj:9.1f}  separable={ss:9.1f}")
