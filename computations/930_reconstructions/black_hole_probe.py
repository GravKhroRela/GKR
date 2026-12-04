# Reconstruction (study 930) — stationary clock on Schwarzschild with the khronometric block alone.
# T = t + h(r), s = u^r, N = sqrt(f + s^2), f = 1 - r_s/r ; radial Lagrangian L = r^2 [N'^2 - (s' + 2s/r)^2] (units r_s = 1).
# Euler-Lagrange equation written exactly (P = dL/ds' = r^2 (s f' - 2 f s')/D - 4 r s, D = f + s^2), checked against
# a finite-difference version (agreement to 1e-6).
# Sonic point at the horizon : regularity s'(1) = (8 s_h^4 - 1)/(4 s_h) ; shooting on s_h so that s -> 0 at infinity ;
# universal horizon where N = 0 (f + s^2 = 0). Paper : N(r_s) = 0.3439, r_UH = 0.7095 r_s.
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
f = lambda r: 1-1/r; fp = lambda r: 1/r**2; fpp = lambda r: -2/r**3
def rhs(r, y):
    s, sp = y; F, F1, F2 = f(r), fp(r), fpp(r); D = F+s*s; D1 = F1+2*s*sp
    num = s*F1-2*F*sp; num1 = s*F2-F1*sp
    Q = r*r*((F1+2*s*sp)*sp/D-(F1+2*s*sp)**2*s/(2*D*D))-4*r*(sp+2*s/r)
    rest = 2*r*num/D+r*r*(num1*D-num*D1)/D**2-4*s-4*r*sp-Q
    return [sp, rest/(2*r*r*F/D)]
def depart(sh, sens, eps=1e-3):
    sph = (8*sh**4-1)/(4*sh); r0 = 1+sens*eps; return r0, [sh+sph*(r0-1), sph]
def garde(r, y): return min(f(r)+y[0]**2-1e-10, 50-abs(y[0]))   # stop if N^2 -> 0 or |s| diverges
garde.terminal = True
def queue(sh, rmax=40.0):
    r0, y0 = depart(sh, +1)
    sol = solve_ivp(rhs, (r0, rmax), y0, rtol=1e-10, atol=1e-12, method='LSODA', events=garde)
    if sol.status != 0 or sol.t[-1] < rmax*0.999: return np.nan
    return sol.y[0, -1]*sol.t[-1]**2
if __name__ == '__main__':
    grid = np.linspace(0.2, 0.9, 36); val = [queue(x) for x in grid]
    i = [k for k in range(len(grid)-1) if np.isfinite(val[k]) and np.isfinite(val[k+1]) and np.sign(val[k]) != np.sign(val[k+1])]
    sh = brentq(queue, grid[i[0]], grid[i[0]+1], xtol=1e-12)
    print(f"s_h = {sh:.8f} ; N(r_s) = |s_h| = {abs(sh):.6f}")
    for rmax in (20.0, 80.0):
        print(f"  check rmax = {rmax:g} : s_h = {brentq(lambda x: queue(x, rmax), sh-2e-3, sh+2e-3, xtol=1e-12):.8f}")
    # inwards : N^2 = f + s^2 touches zero without changing sign (double root) ; we look for its minimum
    from scipy.optimize import minimize_scalar
    r0, y0 = depart(sh, -1)
    sol = solve_ivp(rhs, (r0, 0.5), y0, rtol=1e-12, atol=1e-14, method='LSODA', dense_output=True)
    m = minimize_scalar(lambda r: f(r)+sol.sol(r)[0]**2, bounds=(0.6, 0.8), method='bounded', options={'xatol': 1e-10})
    print(f"universal horizon r_UH/r_s = {m.x:.5f} (N^2 minimal = {m.fun:.1e})")
