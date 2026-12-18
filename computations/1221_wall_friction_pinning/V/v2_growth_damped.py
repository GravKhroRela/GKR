"""1221 / V - Q1 (end): with the SAME damping eta_u = tau_u PI0, how far does a Milky-Way domain born small in a growing
halo get?  Thresholds ~ H^2 (relaxed clock), host-field cost q = G M_c,inh(<r)/r^2 (1220), inherited NFW + DM14 c(M,z),
Fakhouri+2010 histories (lib1220).
 - local birth (no wall): growth rate s = (pi^2/2) max(-A,0)/eta_u, A = E'(0); region where int s dt >= N_e (gradient
   cost neglected: generous);
 - front beyond it: v = max(v_KPP, v_push), v_KPP = pi sqrt2 sqrt(K_u |A|)/eta_u (pulled, A<0),
   v_push = (-E(1) - 2 gamma/R)/(eta_u I), gamma = K_u I, I from the static kink of the tilt-removed well (pushed);
   capped at c.  v may be negative (wall recedes) but not inside the locally born region.
 - labelled charge = inherited charge inside the largest radius reached; r_ex' = where M_law = that charge.
Generous variant: halo frozen at z = 0 for the whole time (thresholds at their lowest).
"""
import numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import brentq
from lib1221 import *

g = SAMPLE[2]
CK = C_KMS * KPC_PER_GYR_PER_KMS          # c in kpc/Gyr
NE = 10.0


def tz_tables(zmax):
    zs = np.linspace(0, zmax, 300)
    tl = np.array([lookback_t(z) for z in zs])
    return zs, tl


def run(tau_u, M0, kind, zb, frozen=False, dt=0.005, verbose=False):
    eta = tau_u * PI0
    zs, tl = tz_tables(zb)
    t_of_z = interp1d(zs, tl[-1] - tl)            # time since z_b
    z_of_t = interp1d(tl[-1] - tl, zs)
    Mz = mah(M0, list(zs), kind) if not frozen else np.full_like(zs, M0)
    M_of_z = interp1d(zs, Mz)
    T = tl[-1]
    rgrid = np.geomspace(0.5, 1500, 500)
    Gint = np.zeros_like(rgrid)
    R = 0.0; Rmax = 0.0
    t = 0.0; out = []
    while t < T - 1e-9:
        z = 0.0 if frozen else float(z_of_t(min(t, T)))
        H = NFW(float(M_of_z(z if not frozen else 0.0)), z)
        rho = H.rho_c(rgrid); q = G * H.M_c(rgrid) / rgrid**2
        A = (U1(q) + q**2 / 2) / FOURPIG - SIGS**2 * rho + PI0 * Ez(z)**2
        s = (np.pi**2 / 2) * np.clip(-A, 0, None) / eta
        Gint += s * dt
        born = rgrid[Gint >= NE]
        Rloc = born.max() if len(born) else 0.0
        if R < Rloc:
            R = Rloc
        if R > 0:
            rho_R = H.rho_c(R); q_R = G * H.M_c(R) / R**2
            A_R = (U1(q_R) + q_R**2 / 2) / FOURPIG - SIGS**2 * rho_R + PI0 * Ez(z)**2
            vk = np.pi * np.sqrt(2) * np.sqrt(KU * max(-A_R, 0)) / eta
            I = kink_I(rho_R, q_R, z)
            E1 = E_sel(1.0, rho_R, q_R, z)
            vp = (-E1 - 2 * KU * I / R) / (eta * max(I, 1e-12))
            v = max(vk, vp) if vk > 0 else vp
            v = np.clip(v, -CK, CK)
            R = max(R + v * dt, Rloc)
        Rmax = max(Rmax, R)
        t += dt
        if verbose and abs((t / 1.0) - round(t / 1.0)) < dt / 2:
            out.append((t, z, R))
    Mlab = (1 - FB) * NFW(float(M_of_z(0.0)), 0.0).M(Rmax) if Rmax > 0 else 0.0
    rex_new = brentq(lambda r: g.Mlaw(r) - Mlab, 1.0, 2000.0) if Mlab > 0 else 0.0
    return R, Rmax, Mlab, rex_new, out


if __name__ == "__main__":
    H0h = NFW(1.2e12, 0.0)
    R_need = brentq(lambda r: (1 - FB) * H0h.M(r) - g.Mc, 50, 2000)
    print(f"MW: M_c = M_law(180) = {g.Mc:.3e}; inherited charge reaches it at R = {R_need:.0f} kpc (M200 = 1.2e12, z = 0)")
    print(f"recoil speed with tau_u: v_rec = 1.80 kpc/Gyr x (370-742 Gyr)/tau_u  (v1)\n")

    print(" tau_u(Gyr) |  case                         | R(z=0)  R_max | labelled charge | r_ex' (kpc) | recoil in 10 Gyr (kpc)")
    for tau in [0.03, 1.0, 3.0, 10.0, 30.0, 100.0, 370.0, 742.0]:
        for (M0, kind, zb, fr) in [(1.2e12, "median", 6.0, False), (1.2e12, "mean", 6.0, False), (1.2e12, "median", 3.0, False),
                                   (1.2e12, "-", 3.0, True), (1.5e12, "median", 6.0, False)]:
            R, Rmax, Mlab, rexn, _ = run(tau, M0, kind if kind != "-" else "median", zb, frozen=fr, dt=0.01 if tau > 0.1 else 0.0005)
            lab = f"M0={M0:.1e} {'frozen z=0' if fr else kind:6s} zb={zb:.0f}"
            rec = 18.0 * 370 / tau, 18.0 * 742 / tau
            print(f"  {tau:7.2f}   | {lab:29s} | {R:6.0f} {Rmax:6.0f} |   {Mlab:.2e}    |   {rexn:6.0f}    | {rec[0]:8.0f} - {rec[1]:.0f}")
        print()

    print("time history, tau_u = 370 Gyr, M0 = 1.2e12 median, z_b = 6:")
    R, Rmax, Mlab, rexn, out = run(370.0, 1.2e12, "median", 6.0, dt=0.01, verbose=True)
    for t, z, Rr in out:
        print(f"   t = {t:5.1f} Gyr after z_b (z = {z:4.2f}): R = {Rr:6.1f} kpc")
