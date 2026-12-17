"""Q1: energy budget of the neutral deficit versus energy available to the charge."""
from core import *

U_CONST = A0**2 / (4 * np.pi * G)          # J/m^3, unit of reduced energy density
SIGMA_STAR = 248e3                          # m/s, v26 latent heat scale
RHO_LAMBDA_C2 = 36 * U_CONST                # v26: A_pol c_d = (6 a0)^2/(4 pi G)
M_TOT = 8.2604                              # R224 closed stock (M_b units)

radii = [300, 400, 500]
print(f"unit a0^2/(4 pi G) = {U_CONST:.4e} J/m^3 ; rho_Lambda c^2 (v26) = {RHO_LAMBDA_C2:.4e} J/m^3")
print(f"sigma*^2 / V_f^2 = {(SIGMA_STAR/VF)**2:.4f}")

def phi_inf_minus(r, spec, r_edge, Gam):
    """Phi(inf) - Phi(r) in V_f^2: law field inside r_edge, A-response to Gam beyond (R231)."""
    inner = quad(lambda s: target(s, spec)['g'], r, r_edge, limit=200)[0]
    outer = quad(lambda s: spec.GA(Gam / s**2), r_edge, np.inf, limit=200)[0]
    return inner + outer

for name, sp in [('uniforme A=18/19', UNIF), ('fenetre R226', WIN)]:
    C = sp.C(); f = sp.f()
    e0 = 8 * C / 3
    print(f"\n=== {name}: C = {C:.8f}, f = {f:.6f}, 8C/3 = {e0:.6f}")
    # charge edge where m* reaches M_TOT - 1
    r_edge = brentq(lambda r: target(r, sp)['m'] - (M_TOT - 1), 40, 200)
    print(f"  charge edge (m* = {M_TOT-1:.4f}): r = {r_edge:.3f} -> R = {r_edge*RB_KPC:.1f} kpc")
    for R in radii:
        r = r_of_kpc(R)
        t = target(r, sp)
        mp = dm_dr(r, sp)
        ke_dens = 0.5 * t['u2'] * mp / r**2            # reduced energy density of orbits
        e_min = e0 - t['g']**2                          # R224 lower bound E_f >= 8C/3 - g^2
        dphi = phi_inf_minus(r, sp, r_edge, M_TOT)
        print(f"  R={R} kpc r={r:.3f}: m'={mp:.5f} KE dens={ke_dens:.4e} "
              f"cost0/KE={e0/ke_dens:.1f}  costmin/KE={e_min/ke_dens:.1f}  approx 16Cr^2/(3f)={16*C*r*r/(3*f):.1f}")
        # generous: every unit of charge mass delivers its whole binding Phi(inf)-Phi(R)
        bind_dens = dphi * mp / r**2
        lat_c = (SIGMA_STAR / VF)**2 * mp / r**2          # latent heat on charge density
        # latent heat on the whole phantom-equivalent density: d(r^2 p*)/dr / r^2
        h = 1e-5
        mph = lambda s: s * s * target(s, sp)['p']
        mph_p = (mph(r*(1+h)) - mph(r*(1-h))) / (2*r*h)
        lat_tot = (SIGMA_STAR / VF)**2 * (mph_p + 0) / r**2
        print(f"      Phi(inf)-Phi(R) = {dphi:.3f} V_f^2 ; cost0/binding = {e0/bind_dens:.1f} ; "
              f"cost0/latent(charge) = {e0/lat_c:.1f} ; cost0/latent(rho_ph) = {e0/lat_tot:.2f}")
    # integrated over crown
    r1, r2 = r_of_kpc(300), r_of_kpc(500)
    cost = e0 * (r2**3 - r1**3) / 3
    cost_min = quad(lambda r: (e0 - target(r, sp)['g']**2) * r * r, r1, r2)[0]
    ke = quad(lambda r: 0.5 * target(r, sp)['u2'] * dm_dr(r, sp), r1, r2)[0]
    dm = target(r2, sp)['m'] - target(r1, sp)['m']
    print(f"  crown 300-500: cost0 = {cost:.1f} M_b V_f^2, costmin = {cost_min:.1f}, KE = {ke:.3f}, "
          f"ratio = {cost/ke:.0f} ; charge mass in crown = {dm:.4f} M_b")
    # payability radius (KE): 16 C r^2 / (3 f) = 1
    rp = np.sqrt(3 * f / (16 * C))
    print(f"  KE pays locally only for r < {rp:.3f} (R < {rp*RB_KPC:.1f} kpc), plateau approximation")
    # cost in physical units and relative to vacuum
    print(f"  cost density = {e0*U_CONST:.3e} J/m^3 = {e0*U_CONST/RHO_LAMBDA_C2:.3e} rho_Lambda c^2")
    cost_J = cost * 6e10 * MSUN * VF**2
    print(f"  crown cost = {cost_J:.3e} J")

# global, absurdly generous bound: whole stock falls to the bottom of a Plummer(3 kpc) well
a = 3.0 / RB_KPC
def g_plummer(r):
    b = r / (r*r + a*a)**1.5
    return gstar(b)
r_edge_u = brentq(lambda r: target(r, UNIF)['m'] - (M_TOT - 1), 40, 200)
depth = quad(g_plummer, 1e-6, r_edge_u, limit=400)[0] + quad(lambda s: UNIF.GA(M_TOT/s**2), r_edge_u, np.inf)[0]
print(f"\nPhi(inf)-Phi(0), Plummer 3 kpc + law + R231 tail: {depth:.2f} V_f^2 ; "
      f"whole stock x depth = {M_TOT*depth:.1f} M_b V_f^2")
# clock penalty (v26): D = 25 rho_c_bar sigma*^2 ; rho_c_bar ~ 0.385 rho_Lambda today
rho_lam = RHO_LAMBDA_C2 / (2.998e8)**2
D = 25 * 0.385 * rho_lam * SIGMA_STAR**2
print(f"clock penalty scale D ~ {D:.2e} J/m^3 = {D/U_CONST:.2e} a0^2/(4piG) (a COST of polarisation in v26)")
