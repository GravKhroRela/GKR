# V 1278 -- Q4 complement : noyau K(y) avec relaxation de Delta_e (couplages fixes, coupure en eps)
import numpy as np
from scipy import integrate, optimize
OUT = '/home/claude/dossiers/1278_energie_libre_he3/V/v1278_q4_relax.txt'
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); lines.append(s)
quad = lambda f, a, b: integrate.quad(f, a, b, epsabs=0, epsrel=1e-12, limit=400)[0]
w = 1e6; D0 = 1.0; L0 = np.log(2*w/D0)
lpar_inv = quad(lambda mu: 3*mu**2*np.arcsinh(w/(D0*mu)), 0, 1)
A = quad(lambda mu: np.arcsinh(w/(D0*mu)), 0, 1)        # = 1/(3lp)+2/(3lq) au couplage critique
def De_of_y(y):
    g = lambda D: quad(lambda mu: 3*mu**2*np.arcsinh(w/np.sqrt(D*D*mu*mu+y*y)), 0, 1) - lpar_inv
    if g(0.0) <= 0: return 0.0
    return optimize.brentq(g, 0.0, D0, xtol=1e-15)
def K_relax(y):
    D = De_of_y(y)
    return quad(lambda mu: np.arcsinh(w/np.sqrt(D*D*mu*mu+y*y)), 0, 1)/A, D
def K_fix(y):
    return quad(lambda mu: np.arcsinh(w/np.sqrt(D0*D0*mu*mu+y*y)), 0, 1)/A
P(f'w/Delta0={w:g}, L0={L0:.6f}, A={A:.10f} (L0+1={L0+1:.10f})')
yc = optimize.brentq(lambda y: np.arcsinh(w/y) - lpar_inv, 0.1, 10, xtol=1e-14)
P(f'Delta_e s annule a y_c = {yc:.10f} Delta0 ; forme fermee e^(-1/3) = {np.exp(-1/3):.10f} (rel {abs(yc-np.exp(-1/3))/np.exp(-1/3):.1e})')
P(' y/D0      Delta_e/D0   K_relaxe      K(De fixe)    ln(2w/y)/(L0+1)')
for y in [1e-3, 1e-2, 0.1, 0.3, 0.6, 0.7, 0.8, 2.0, 10., 1e3]:
    Kr, D = K_relax(y); Kf = K_fix(y)
    P(f'{y:8.3g}  {D:10.6f}  {Kr:.10f}  {Kf:.10f}  {np.log(2*w/y)/(L0+1):.10f}')
P('petit y : (K_relaxe - K_fixe)/y^2, attendu 3/(2A) (energie : -(3/4) y^4 ; la pente profonde, ordre y dans 1-K, est inchangee) :')
for y in [1e-3, 3e-3, 1e-2]:
    Kr, D = K_relax(y); P(f'  y={y}: {(Kr-K_fix(y))/y**2:.5f} vs 3/(2A)={1.5/A:.5f} ; dDe/y^2 = {(D-1)/y**2:.4f} (attendu -3/2)')
open(OUT, 'w').write('\n'.join(lines)+'\n')
