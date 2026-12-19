"""Q2 - can an Andreev-like conversion at the wall be the source of conserved activity (track C of 1234)?
Energy bound: creating activity dQ at a stationary track-C domain costs mu dQ (mu = dE/dQ), mu >= PI0/2 always.
The only energy an accreting domain receives at its wall is the step + fall of the charge, e = sig*^2 + v0^2/2 per mass.
    => Q_harvested <= M_acc * e / mu .
Needs (1234, track C canonical): Q_min = 3.49e8 kpc^3 (R_eq = 1.25 ell) ; MW law intact Q >= 1.9-2.1e9 (mu ~ 0.74-0.76) ;
dwarf M_b = 1e9: Q ~ 3e9 (mu ~ 0.71). Birth activity (1234, NFW, z=0): 1.8e6, 2.0e7, 2.2e8, 7.0e8 for M200 = 1e10..3e12.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1239/V")
import numpy as np
from scipy.integrate import solve_ivp
from lib1239 import G, PI0, SIGS, NFW, FB, Mdot_F10, v_infall, GYR, N_MW, C_KMS, H0_KPC

s2 = SIGS**2
ELL = 349.0
OM, OL = 0.315, 0.685

def t_of_z(z):
    """cosmic time (Gyr) in flat LCDM"""
    H0 = 67.4 / 977.8                    # 1/Gyr
    return 2 / (3 * H0 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / OM) * (1 + z)**-1.5)

def history(M0, kind="mean", zmax=8.0):
    """integrate Fakhouri+10 mean (or median) growth backwards: dM/dz = -Mdot(M,z) dt/dz"""
    def rhs(z, y):
        M = np.exp(y[0])
        dtdz = -1.0 / ((1 + z) * (67.4 / 977.8) * np.sqrt(OM * (1 + z)**3 + OL))   # Gyr per unit z
        return [Mdot_F10(M, kind, z) * dtdz / M]
    sol = solve_ivp(rhs, (0, zmax), [np.log(M0)], dense_output=True, rtol=1e-8)
    return lambda z: np.exp(sol.sol(z)[0])

print("=== (1) energy harvested at the wall since polarization vs energy needed to create the activity ===")
Q_need_MW = (1.9e9, 2.1e9); mu_MW = 0.75
H = NFW(1.2e12)
for kind in ("median", "mean"):
    Mz = history(1.2e12, kind)
    for zp in (2.0, 4.0, 7.0):
        Macc = (1 - FB) * (1.2e12 - Mz(zp))
        for R in (300.0, 550.0):
            v0 = float(v_infall(H, R))
            e_step = s2; e_all = s2 + 0.5 * v0**2
            Q_step = Macc * e_step / (mu_MW * PI0); Q_all = Macc * e_all / (mu_MW * PI0)
            Q_floor = Macc * e_all / (0.5 * PI0)
            print(f" {kind:6s} z_pol={zp:3.0f} M200(z_pol)={Mz(zp):.2e}  charge accreted {Macc:.2e}  R={R:3.0f}:"
                  f" Q<= {Q_step:.2e} (step only, mu=0.75) | {Q_all:.2e} (step+fall) | {Q_floor:.2e} (floor mu=PI0/2)"
                  f"  need {Q_need_MW[0]:.1e}-{Q_need_MW[1]:.1e}")
Macc_v27 = (0.75 * N_MW, 0.99 * N_MW)
for Ma in Macc_v27:
    v0 = float(v_infall(H, 300.0))
    print(f" v27 inventory fraction: accreted {Ma:.2e}: Q <= {Ma*(s2+0.5*v0**2)/(mu_MW*PI0):.2e} (step+fall, 100 % efficiency)")

print("\n dwarf (M_b = 1e9, V_f = 62, N = 7.1e10, need Q ~ 3e9 at mu ~ 0.71):")
N_d = 7.1e10; Vf_d = 62.0
for frac in (0.75, 0.99):
    Ma = frac * N_d
    e_all = s2 + Vf_d**2                 # fall from far: v0^2/2 ~ V_f^2 (generous)
    Q = Ma * e_all / (0.71 * PI0)
    print(f"  accreted {Ma:.2e}: Q <= {Q:.2e} ; need 3e9 : short by x{3e9/Q:.0f}")
print("\n halos (charge accreted = whole charge of the halo, step + V200^2, mu = PI0/2 floor) vs Q_min = 3.49e8:")
for M in (1e10, 1e11, 1e12, 3e12):
    Hh = NFW(M)
    Qmax = (1 - FB) * M * (s2 + Hh.V200**2) / (0.5 * PI0)
    print(f"  M200 = {M:.0e}: V200 = {Hh.V200:5.1f}  Q_max = {Qmax:.2e}  (Q_max/Q_min = {Qmax/3.49e8:.2f})")

print("\n=== (2) establishment time vs dissolution time of a sub-critical domain ===")
ell_c_Myr = ELL / C_KMS / GYR * 1e3
print(f" ell/c = {ell_c_Myr:.2f} Myr ; a domain with Q < Q_min has no stationary state: it spreads in a few ell/c (1234)")
for M, Qb in ((1e12, 2.2e8), (3e12, 7.0e8), (1e11, 2.0e7), (1e10, 1.8e6)):
    Hh = NFW(M)
    Mc = (1 - FB) * Mdot_F10(M, "mean")
    R = 2 * Hh.R200
    v0 = Hh.V200
    Qdot = Mc * (s2 + 0.5 * v0**2) / (0.5 * PI0)          # floor mu, 100 % efficiency, z=0 rate
    tmin = max(3.49e8 - Qb, 0) / Qdot
    print(f"  M200={M:.0e}: Q_birth={Qb:.1e}, Qdot <= {Qdot:.2e} kpc^3/Gyr -> time to Q_min >= {tmin:6.2f} Gyr"
          f" = {tmin*1e3/ell_c_Myr:8.0f} ell/c ; to 2e9: {max(2e9-Qb,0)/Qdot:6.1f} Gyr")

print("\n=== (3) heating that a 100 %-efficient conversion would still leave: fall energy alone ===")
Vf = 173.3
for R in (300.0, 400.0, 550.0):
    v0 = float(v_infall(H, R))
    tau_fall = 4 * (0.5 * v0**2) / (3 * Vf**2)
    print(f"  R={R:.0f}: if only the step were removed, the charge keeps v0^2/2 = {0.5*v0**2:.0f} (km/s)^2 -> tau = {tau_fall:.2f} (limit 0.03)")
