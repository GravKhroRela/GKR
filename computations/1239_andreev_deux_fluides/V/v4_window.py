"""Q3/Q4 - the best two-fluid configuration, and what it breaks.
Configuration: the law charge reaches the wall at R (rho_law(R) = V_f^2/(4 pi G R^2)); below T_c the normal component
is uniform (no force inside the zone of the law, so SPARC's tau bound, a gradient bound, does not apply); the wall sits
where degeneracy ends (rho_n(m, T) = rho_law(R)), so that the normal pressure falls across the wall.
Push (upper estimate, 1232 counting: the pressure jump of a fluid that reads lambda acts on the wall):
    F = c_eos sigma_T^2 rho_law(R) (1 - exp(-sig*^2/sigma_T^2)),  c_eos = zeta(5/2)/zeta(3/2) (bath) or 1 (classical gas)
    ceiling (sigma_T -> infinity, gas unbound): sig*^2 rho_law(R).
Needs: v27 trial profiles (13-17 at 230-300 ; 1.6-1.8 at ~500) ; 1234 stationary (2.5-3.7 at 230-300 ; 1.3-1.8 near 500 ;
0.75-0.95 at 700-900) - all computed with the law charge ending at r_ex = 180 (they change if it reaches the wall: [O]).
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1239/V")
import numpy as np
from lib1239 import G, PI0, SIGS, N_MW, VF_MW, Mb_MW, bose_normal, NFW, phi_nfw, GYR, RHOCRIT0, ZETA32, ZETA52

s2 = SIGS**2
ce = ZETA52 / ZETA32
need = {250: (2.5, 15.0), 300: (2.5, 3.7), 400: (1.3, 2.2), 500: (1.3, 1.8), 700: (0.75, 0.95), 900: (0.75, 0.95)}
H = NFW(1.2e12)

def m_threshold(rho, sig):
    rn1, _, _ = bose_normal(1.0, sig)
    return (rho / rn1)**0.25                         # rho_n ~ m^4 sigma^3

print("Milky Way, V_f = %.1f km/s ; inventory needed to reach R: N(<R) = V_f^2 R / G (Kravtsov: %.2e within 180 kpc)" % (VF_MW, N_MW))
print(" R    N(<R)   rho_law(R)  sigma_T  m(eV)  F_bath  F_classical  ceiling  need(stat/trial)   t_leak(Gyr)  E_th(uniform bath)")
for R, (nlo, nhi) in need.items():
    rho = VF_MW**2 / (4 * np.pi * G * R**2)
    NR = VF_MW**2 * R / G
    vesc2 = -2 * phi_nfw(H, R)
    for sig in (150.0, 200.0, 248.0, 350.0):
        x = s2 / sig**2
        Fb = ce * sig**2 * rho * (1 - np.exp(-x)) / PI0
        Fc = sig**2 * rho * (1 - np.exp(-x)) / PI0
        ceil = s2 * rho / PI0
        m = m_threshold(rho, sig)
        tl = R / (3 * sig) * np.exp((s2 + vesc2 / 2) / sig**2) / GYR
        Eth = 1.5 * ce * sig**2 * rho * 4 / 3 * np.pi * R**3
        print(f" {R:3d}  {NR:.2e}  {rho:8.2e}  {sig:5.0f}   {m:5.2f}  {Fb:5.2f}   {Fc:5.2f}      {ceil:5.2f}   {nlo:4.2f}-{nhi:4.1f}"
              f"        {tl:7.1f}     {Eth:.2e}")
print(" accreted energy since polarization (step + fall), 0.6-1.0e12 Msun x 7-8e4 (km/s)^2 = 4-8e16 Msun (km/s)^2 (v2)")

print("\n best ratio F_bath / need (sigma_T <= sig*, stationary needs, i.e. the most favourable):")
for R, (nlo, nhi) in need.items():
    rho = VF_MW**2 / (4 * np.pi * G * R**2)
    Fb = ce * s2 * rho * (1 - np.exp(-1)) / PI0
    print(f"  R={R:3d}: F_bath(sig*) = {Fb:5.2f} PI0 ; need {nlo:4.2f}-{nhi:5.2f} -> ratio {Fb/nhi:4.2f}-{Fb/nlo:4.2f}")

print("\n=== classical hot gas (not degenerate) inside the zone of the law: its gradient acts like tau ===")
# isothermal gas at sigma in a flat-V potential: rho ~ r^-(V^2/sigma^2) ; pressure gradient / (rho_law g) at r
for sig in (200.0, 248.0):
    p = VF_MW**2 / sig**2
    for R in (300.0, 500.0):
        rhoR = VF_MW**2 / (4 * np.pi * G * R**2)
        for r in (30.0, 75.0):
            rho_g = rhoR * (R / r)**p
            rho_law = VF_MW**2 / (4 * np.pi * G * r**2)
            grad = p * sig**2 * rho_g / r
            frac = grad / (rho_law * VF_MW**2 / r)
            print(f"  sigma={sig:3.0f}, wall R={R:3.0f}: at r={r:4.0f} kpc gas/law = {rho_g/rho_law:5.3f}, pressure-gradient share of the support"
                  f" = {frac:5.3f} (tau-like ; SPARC: < 0.03)")

print("\n=== dwarfs: same construction (V_f = 62 km/s), ceiling and bath at sig* ===")
Vd = 62.0
for R in (100.0, 200.0, 300.0, 850.0):
    rho = Vd**2 / (4 * np.pi * G * R**2)
    Fb = ce * s2 * rho * (1 - np.exp(-1)) / PI0
    print(f"  R={R:4.0f}: rho_law = {rho:.2e}, F_bath(sig*) = {Fb:6.3f} PI0, ceiling sig*^2 rho = {s2*rho/PI0:6.3f} PI0 (floor of any deficit: 0.5 PI0)")

print("\n=== the scaling that decides: F_bath / F_need ~ sigma_T^2 V_f^2 / (G R^2 PI0) ; at fixed R the bath falls as V_f^2 ===")
for V in (62.0, 100.0, 173.3, 250.0):
    R0 = np.sqrt(ce * s2 * (1 - np.exp(-1)) * V**2 / (4 * np.pi * G) / (0.5 * PI0))
    print(f"  V_f = {V:5.1f}: F_bath(sig*) reaches the absolute floor PI0/2 only for R < {R0:6.1f} kpc")

print("\n=== heat budget of the bath vs heat brought by the charge that must build the inventory (accreted share 75-99 %) ===")
from lib1239 import v_infall
for R in (300.0, 400.0, 500.0):
    rho = VF_MW**2 / (4 * np.pi * G * R**2)
    NR = VF_MW**2 * R / G
    v0 = float(v_infall(H, R)); vesc2 = float(-2 * phi_nfw(H, R))
    e_a = s2 + 0.5 * v0**2
    e_e = s2 + 0.5 * vesc2
    for sig in (200.0, 248.0):
        Eth = 1.5 * ce * sig**2 * rho * 4 / 3 * np.pi * R**3
        for f_acc in (0.75, 0.99):
            Macc = f_acc * NR
            Eacc = Macc * e_a
            Mesc = max(Eacc - Eth, 0) / e_e
            kept = Macc - Mesc
            Nfinal = (1 - f_acc) * NR + kept
            print(f"  R={R:3.0f} sigma_T={sig:3.0f}: E_th={Eth:.2e} = {Eth/Eacc:4.2f} of accreted heat {Eacc:.2e};"
                  f" escape must remove {Mesc:.2e} -> inventory {Nfinal:.2e} = {Nfinal/NR:4.2f} of the {NR:.2e} needed (accreted share {f_acc})")
