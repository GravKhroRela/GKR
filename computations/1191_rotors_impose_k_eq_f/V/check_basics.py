"""Sanity checks against the notes' quoted numbers."""
from core import *

print(f"r_b = {RB_KPC:.4f} kpc, V_f = {VF_KMS:.3f} km/s")
print(f"f(uniform 18/19) = {UNIF.f():.6f}, C = {UNIF.C():.6f}")
print(f"window: C = {WIN.C():.8f}, f = {WIN.f():.6f}, gain C_unif/C_win = {UNIF.C()/WIN.C():.3f}")
# A = 1 rotors alone reproduce the law with baryons only
for r in [1.0, 5.0, 35.0]:
    b = 1 / r**2
    print(f"  r={r}: G_1(b) - g*(b) = {FULL.GA(b) - gstar(b):.2e}")
for R in [300, 400, 500]:
    r = r_of_kpc(R)
    for name, sp in [('unif', UNIF), ('win', WIN)]:
        t = target(r, sp)
        print(f"R={R} {name}: g*={t['g']:.6f} m*={t['m']:.5f} Mc={t['m']*6e10:.5e} Msun "
              f"q/p={t['q']/t['p']:.5f} u*={np.sqrt(t['u2']):.6f} V*={np.sqrt(t['u2'])*VF_KMS:.3f}")
f = UNIF.f(); C2 = 1 - UNIF.A/(2-UNIF.A)**3
print(f"J0 = C2/f - 5/16 = {C2/f - 5/16:.4f}")
