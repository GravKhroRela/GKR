"""Q4: thermal fate of the free charge in the central polarised domain (lambda = 1, contact active)
and Q3(d) side effect (captured mass).  Order-of-magnitude, NFW (DM14) without BCG unless stated."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq, fsolve
from scipy.integrate import quad, solve_ivp
from common import *

# SI
Gsi, hbar, hP = 6.674e-11, 1.0546e-34, 6.626e-34
eV = 1.78266e-36            # kg
kpc = 3.0857e19
Msun = 1.989e30
yr = 3.156e7
RHO_SI = Msun / kpc**3      # 1 Msun/kpc^3 in kg/m^3
kap = KAPPA * kpc**2

def sig_over_m(m_eV):
    m = m_eV * eV
    a = Gsi * kap * m**3 / hbar**2
    return 8 * np.pi * a**2 / m, a

def jeans_sigma(n, r):
    f = lambda x: n.rho(x) * n.g(x)
    return np.sqrt(quad(f, r, 200 * n.R200, limit=400)[0] / n.rho(r))

for M in [4e14, 1e15]:
    n = NFW(M)
    rp = brentq(lambda r: FC * n.rho(r) - RHO_SAT - PEN['coex'] * RHOBAR_C, 1e-4, n.R200)
    print(f"\n===== M200 = {M:.0e}, r_p = {rp:.1f} kpc =====")
    for r in [2, 5, 10, 20, rp]:
        rho = FC * n.rho(r); s = jeans_sigma(n, r)
        print(f"  r = {r:5.1f} kpc: rho_c = {rho:.3e} Msun/kpc^3, sigma_1D = {s:.0f} km/s, "
              f"t_ff = sqrt(r^3/GM) = {np.sqrt(r**3/(G*n.M(r)))*977.8:.1f} Myr")
    r = 10.0; rho = FC * n.rho(r); s = jeans_sigma(n, r)
    rho_si = rho * RHO_SI; v = np.sqrt(3) * s * 1e3
    print("  m [eV] | sigma/m [cm^2/g] | k a | t_coll(10 kpc) | tau across r_p | D=n lam^3 | f_n (fixed E) | v_normal [km/s]")
    for m_eV in [1e-3, 2e-3, 6e-3, 1e-2, 1e-1, 1.0, 1.8, 5.0, 10.0, 30.0]:
        sm, a = sig_over_m(m_eV)
        m = m_eV * eV
        k = m * v / hbar
        tcoll = 1 / (rho_si * sm * v) / yr
        tau = FC * n.rho(rp / 2) * RHO_SI * sm * rp * kpc
        Dg = rho_si * hP**3 / ((2 * np.pi)**1.5 * m**4 * (s * 1e3)**3)
        if Dg > 2.612:
            # ideal Bose gas at fixed energy E/N = 1.5 m sigma^2: E/N = 0.770 kT (T/Tc)^{3/2}, kTc = kT0 (D/2.612)^{2/3}
            x = (1.5 / 0.770 * (2.612 / Dg)**(2 / 3))**0.4   # T/Tc
            fn = x**1.5
            vn = s * np.sqrt(1.0 / fn)   # rms-ish speed of the normal quanta carrying the energy
        else:
            fn, vn = 1.0, s
        print(f"  {m_eV:7.0e} | {sm*10:10.3e} | {k*a:8.1e} | {tcoll:10.2e} yr | {tau:10.2e} | {Dg:9.2e} | {fn:9.2e} | {vn:9.0f}")
    # escape speed from centre (NFW, to 10 R200)
    vesc = np.sqrt(2 * quad(lambda x: n.g(x), 1.0, 10 * n.R200, limit=400)[0])
    print(f"  escape speed from 1 kpc to 10 R200: {vesc:.0f} km/s")
    # m where D = 2.612 at r = 10 kpc and at r_p
    for rr in [2.0, 10.0, rp]:
        rho_si = FC * n.rho(rr) * RHO_SI; ss = jeans_sigma(n, rr) * 1e3
        mD = (rho_si * hP**3 / ((2 * np.pi)**1.5 * 2.612 * ss**3))**0.25 / eV
        print(f"  degeneracy threshold (D = 2.612) at r = {rr:.1f} kpc: m = {mD:.2f} eV")
    # m where tau = 1 and t_coll = 1 Gyr
    mt = brentq(lambda me: FC * n.rho(rp / 2) * RHO_SI * sig_over_m(me)[0] * rp * kpc - 1, 1e-6, 10)
    print(f"  tau(r_p) = 1 at m = {mt:.2e} eV")

    # --- condensed free excess: unsupported, only contact pressure P = 2 pi G kappa rho^2 (n = 1 polytrope)
    Rpoly = np.pi * np.sqrt(KAPPA)
    Mex = FC * n.M(rp) - A0 * rp**2 / G
    print(f"  free excess in r_p (charge - a0 r_p^2/G) = {Mex:.3e} Msun ; n=1 polytrope radius pi sqrt(kappa) = {Rpoly:.2f} kpc")
    print(f"  sqrt(G M_ex / R_poly) = {np.sqrt(G*Mex/Rpoly):.0f} km/s ; Sigma = M_ex/(pi R^2) = {Mex/(np.pi*Rpoly**2)/1e6:.0f} Msun/pc^2")
    # contact length in the supported part: l_c^2 ~ kappa a0 / 2q
    print(f"  contact core length on the supported branch at q = a0: sqrt(kappa/2) = {np.sqrt(KAPPA/2):.2f} kpc")

    # --- loss-cone capture: mass on orbits with pericentre < r_p (isotropic, Monte Carlo with Eddington-free Gaussian)
    rng = np.random.default_rng(1)
    rgrid = np.logspace(np.log10(rp), np.log10(n.R200), 60)
    Mcap = 0.0; Mcap_lt = {100: 0.0, 300: 0.0, 'R500': 0.0}
    R500 = n.R_delta(500)
    Phi = lambda x: -4 * np.pi * G * n.rhos * n.rs**3 * np.log1p(x / n.rs) / x
    for i in range(len(rgrid) - 1):
        r0 = np.sqrt(rgrid[i] * rgrid[i + 1])
        dM = FC * (n.M(rgrid[i + 1]) - n.M(rgrid[i]))
        s = jeans_sigma(n, r0)
        vv = rng.normal(0, s, (4000, 3))
        E = 0.5 * np.sum(vv**2, 1) + Phi(r0)
        J = r0 * np.sqrt(vv[:, 1]**2 + vv[:, 2]**2)
        # pericentre < rp  <=>  E - Phi(rp) - J^2/(2 rp^2) > 0  (orbit reaches rp)
        reach = 2 * (E - Phi(rp)) * rp**2 > J**2
        f = reach.mean()
        Mcap += f * dM
        for key, Rl in [(100, 100.0), (300, 300.0), ('R500', R500)]:
            if r0 > Rl:
                Mcap_lt[key] += f * dM
    print(f"  mass (r_p < r < R200) on orbits with pericentre < r_p: {Mcap:.3e} Msun = {Mcap/Mex:.1f} x free excess")
    for key in [100, 300, 'R500']:
        Rl = R500 if key == 'R500' else key
        print(f"    of which from beyond {key}: {Mcap_lt[key]:.3e} -> M_tot(<{Rl:.0f} kpc) change {100*Mcap_lt[key]/n.M(Rl):+.2f} % "
              f"(M_tot = {n.M(Rl):.3e})")

# ------------------------------------------------------------------ (ii) non-degenerate fluid regime
print("\n===== Q4(ii): non-degenerate collisional fluid inside r_p =====")
print("Isotropic Jeans equilibrium == hydrostatic equilibrium with P = rho sigma^2: a local, adiabatic thermalisation")
print("of the isotropic NFW cusp leaves it unchanged (no core).  Check entropy K = sigma^2 rho^(-2/3) increases outward:")
for M in [4e14, 1e15]:
    n = NFW(M)
    rp = brentq(lambda r: FC * n.rho(r) - RHO_SAT - PEN['coex'] * RHOBAR_C, 1e-4, n.R200)
    rr = np.array([1, 3, 10, rp])
    K = np.array([jeans_sigma(n, x)**2 * (FC * n.rho(x))**(-2 / 3) for x in rr])
    print(f"  M200={M:.0e}: K(r)/K(r_p) at r = {rr.round(1)} : {np.round(K/K[-1], 3)}  (dlnK/dlnr ~ {np.polyfit(np.log(rr), np.log(K), 1)[0]:.2f})")

    # upper bounds: fully mixed fluid inside r_p (same mass, same boundary pressure), baryons = (1-FC) NFW static
    Min = FC * n.M(rp)
    sp = jeans_sigma(n, rp)
    Pb = FC * n.rho(rp) * sp**2
    Mb = lambda r: (1 - FC) * n.M(r)

    def shoot(params, gamma):
        lrho0, lK = params
        rho0, K = np.exp(lrho0), np.exp(lK)
        def rhs(r, y):
            P, Mf = y
            P = max(P, 1e-30)
            rho = (P / K)**(1 / gamma) if gamma != 1 else P / K
            return [-rho * G * (Mf + Mb(r)) / r**2, 4 * np.pi * r**2 * rho]
        P0 = K * rho0**gamma if gamma != 1 else K * rho0
        r0 = 1e-3
        sol = solve_ivp(rhs, [r0, rp], [P0, 4 / 3 * np.pi * r0**3 * rho0], rtol=1e-9, atol=1e-6, dense_output=True)
        return sol
    for gamma, lab in [(5 / 3, 'isentropic (mixed entropy)'), (1.0, 'isothermal (conducted)')]:
        def res(params):
            sol = shoot(params, gamma)
            P, Mf = sol.y[:, -1]
            return [np.log(max(Mf, 1e-30) / Min), np.log(max(P, 1e-30) / Pb)]
        guess = [np.log(FC * n.rho(rp)), np.log(sp**2 * (FC * n.rho(rp))**(1 - gamma))]
        sol_p = fsolve(res, guess, full_output=True)
        p = sol_p[0]
        sol = shoot(p, gamma)
        rr = np.logspace(-3, np.log10(rp), 400)
        P = sol.sol(rr)[0]; K = np.exp(p[1])
        rho = (P / K)**(1 / gamma) if gamma != 1 else P / K
        rho0 = rho[0]
        rc = rr[np.argmax(rho < rho0 / 2)] if np.any(rho < rho0 / 2) else np.inf
        slope10 = np.gradient(np.log(rho), np.log(rr))[np.argmin(abs(rr - 10))]
        print(f"   {lab:28s}: converged={sol_p[2]==1}, rho0 = {rho0:.3e} (NFW at 1 kpc {FC*n.rho(1):.3e}), "
              f"r(rho0/2) = {rc:.1f} kpc, slope at 10 kpc = {slope10:.2f}, rho(r_p)/rho_NFW(r_p) = {rho[-1]/(FC*n.rho(rp)):.2f}")
