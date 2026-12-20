# v1273_anderson.py -- variante "Anderson" de P1 (vertex complet : seule la densite d'etats moyenne
# est lissee par la lorentzienne, modele de Lloyd) : K_A(y) = Int N_Gam(x)/sqrt(x^2+y^2) dx, x in R.
# On cherche y* (polarisation spontanee, K_A(y*) = 1) et l'equivalent eps_eq = -6 y*.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
OUT = "/home/claude/dossiers/1273_anderson_polaire/V/v1273_anderson_out.txt"
L = []
def P(s): L.append(s); print(s)
def Nsm(xp, G):
    # convolution analytique de 3x sur [0,1/3] par la lorentzienne de demi-largeur G
    a, b = (0 - xp), (1/3 - xp)
    # Int_0^{1/3} 3x G/(pi((xp-x)^2+G^2)) dx, x = xp + t
    I1 = (G/np.pi)*0.5*np.log((b*b + G*G)/(a*a + G*G))      # Int t/(t^2+G^2)
    I0 = (1/np.pi)*(np.arctan(b/G) - np.arctan(a/G))          # Int G/(t^2+G^2)
    return 3*(G*I1/G*1.0 + xp*I0) if False else 3*(I1 + xp*I0)
def KA(y, G):
    f = lambda x: Nsm(x, G)/np.hypot(x, y)
    pts = sorted(set([-10*G, -G, -y, 0.0, y, G, 10*G, 1/3]))
    pts = [p for p in pts if -5 < p < 5]
    s = 0.0; edges = [-50] + pts + [50]
    for a, b in zip(edges[:-1], edges[1:]):
        s += quad(f, a, b, epsabs=0, epsrel=1e-11, limit=400)[0]
    s += quad(f, -np.inf, -50, epsabs=0, epsrel=1e-10)[0] + quad(f, 50, np.inf, epsabs=0, epsrel=1e-10)[0]
    return s
P(f"controle Nsm(0,1e-4) = {Nsm(0,1e-4):.6e} (attendu 7.746130e-04)")
P(f"controle K_A(1e-6,1e-4) = {KA(1e-6,1e-4):.6f} (attendu 1.012515)")
for G in [1e-4, 1e-5, 1e-6, 1e-7]:
    ys = brentq(lambda y: KA(y, G) - 1, 1e-14, 0.2, xtol=1e-16, rtol=1e-10)
    N0 = Nsm(0, G)
    P(f"Gam={G:.0e}: N(0)={N0:.4e}  y*={ys:.4e}  eps_eq=-6y*={-6*ys:.4e}  y*/N0={ys/N0:.4f}")
Gs = brentq(lambda lg: 6*brentq(lambda y: KA(y, 10**lg) - 1, 1e-16, 0.2, xtol=1e-18, rtol=1e-10) - 1.3e-4, -10, -4, xtol=1e-6)
P(f"Gam tel que 6 y* = 1.3e-4 : {10**Gs:.4e}")
open(OUT, "w").write("\n".join(L) + "\n")
