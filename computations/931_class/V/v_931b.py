"""931 V (version 2, written after the quasi-static version whose limits are stated in v931_results.txt) — code independent of E.
Synchronous gauge, sub-horizon mode at fixed k ; perturbations : delta_c, delta_b, h', chi, chi'. Radiation in the background only (Meszaros),
baryons frozen until recombination, then subject to gravity. Equations of Audren et al. (16a), (18), (19) ; h'' + H h' = -8 pi G a^2 delta rho ;
eta' from the 0i constraint with theta_dm = -Y k^2 chi/(1-Y). Alpha terms omitted (as in the protocol)."""
import numpy as np
from scipy.integrate import solve_ivp
h = 0.6732117; wb, wc = 0.0223828, 0.1201075
H0 = 100*h/2.99792458e5  # Mpc^-1
Ob, Oc = wb/h**2, wc/h**2; Onu = 0.06/93.14/h**2
Or = 2.47e-5/h**2*(1+0.2271*3.046); OL = 1-Ob-Oc-Or-Onu
a_rec = 1/1090.
def Hc(a): return a*H0*np.sqrt((Ob+Oc+Onu)/a**3+Or/a**4+OL)          # conformal Hubble
def Hcp(a):  # dℋ/dτ = a^2 H0^2 [ -(1/2)Om/a^3 - Or/a^4 + OL ]
    return a**2*H0**2*(-0.5*(Ob+Oc+Onu)/a**3-Or/a**4+OL)
def run(k, Y, c2, boa, B, M2, a_ini=1e-6):
    def rhs(tau, y):
        a, dc, db, hp, chi, chip = y
        H = Hc(a); rc = 3*H0**2*Oc/a**3; rb = 3*H0**2*Ob/a**3   # 8 pi G rho (Mpc^-2)
        etap = -0.5*a**2*rc*Y*chi/(1-Y)                             # k^2 eta' = 4 pi G a^2 rho_c theta_dm
        dpdt = -H*hp - a**2*(rc*dc + rb*db*(a > a_rec))
        return [a*H, -hp/2 + Y/(1-Y)*k*k*chi, (-hp/2 if a > a_rec else 0.0), dpdt, chip,
                -0.5*c2*hp - 2*boa*etap - 2*H*chip - ((1+B)*H*H + (1-B)*Hcp(a) + c2*k*k + M2/a)*chi]
    # start : radiation, delta_c ∝ ln a (sub-horizon growing mode), chi = 0
    tau0 = 1/(H0*np.sqrt(Or))*a_ini
    y0 = [a_ini, 1.0, 0.0, -2*1.0/tau0, 0.0, 0.0]
    ev = lambda t, y: y[0]-1.0; ev.terminal = True
    sol = solve_ivp(rhs, (tau0, 2e5), y0, events=ev, rtol=1e-9, atol=1e-14, method='LSODA', max_step=50.0)
    a, dc, db = sol.y[0, -1], sol.y[1, -1], sol.y[2, -1]
    return (Oc*dc+Ob*db)/(Oc+Ob)
c2 = 0.02
lines = []
for kh in [0.1, 1.0]:
    k = kh*h
    d0 = run(k, 0.0, c2, 0.5, 3*c2-1, 0.0)
    for tag, Y, boa, B, M2 in [('PN', 1e-2, 0.5, 3*c2-1, 0.0), ('boa0', 1e-2, 0.0, 0.0, 0.0), ('PN', 1e-3, 0.5, 3*c2-1, 0.0)]:
        d = run(k, Y, c2, boa, B, M2)
        lines.append(f'k={kh} h/Mpc  {tag}  Y={Y:g}  dP/P = {(d/d0)**2-1:.4e}  (/Y {((d/d0)**2-1)/Y:.2f})')
        print(lines[-1], flush=True)
open('v931b_results.txt', 'w').write('\n'.join(lines)+'\n')
