"""Q3: torque of a quadrupolar component of the neutral field x, amplitude eps (relative)."""
from core import *

T_H = 13.8  # Gyr
print("tangential force per unit mass F_phi = c_g * eps * x0, c_g = 2/|alpha| in [2/3, 2] (alpha: radial power of the m=2 potential)")
for R in [300, 400, 500]:
    r = r_of_kpc(R); t = target(r, UNIF)
    x0 = t['x'] * A0                      # m/s^2
    V = np.sqrt(t['u2']) * VF
    Rm = R * KPC
    tdyn = Rm / V / GYR
    for cg in [2/3, 1.0, 2.0]:
        tJ_eps = V / (cg * x0) / GYR      # t_J * eps, Gyr ; J/tau with tau = cg eps x0 R, J = V R
        print(f"  R={R} cg={cg:.2f}: x0/g = {t['x']/t['g']:.4f}, R/V = {tdyn:.3f} Gyr, "
              f"t_J = {tJ_eps:.3f}/eps Gyr ; eps needed (coherent, t_J < {T_H} Gyr) = {tJ_eps/T_H:.3f}")
    # non-resonant static pattern: oscillation amplitude of J
    print(f"    static non-resonant pattern: |dJ|/J ~ cg*eps*(x0/g)/2 = {0.5*t['x']/t['g']:.3f}*cg*eps (no secular change)")
# sources of eps
print("\nsources of eps (order of magnitude):")
for R in [300, 500]:
    for Rd in [3.0, 5.0]:
        epsb = 0.5 * (Rd / R)**2     # quadrupole of a disk, relative, halved by deep response g ~ sqrt(n)
        print(f"  baryonic disk Rd={Rd} kpc at R={R}: eps ~ {epsb:.1e}")
GM1 = 1e12 * GMSUN
for D in [0.8, 1.5]:
    for R in [300, 500]:
        V = VF
        eps = GM1 * (R * KPC)**2 / ((D * 1e3 * KPC)**3 * V**2)
        print(f"  external tide M'=1e12 Msun at D={D} Mpc, R={R} kpc: eps ~ {eps:.3f}")
