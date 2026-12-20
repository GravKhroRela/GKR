# 1266 / V -- v3 : la correction 5/8 exige N impaire (rho'(0) = 0) ; sinon terme g_b ln g_b
# rho(D) = c (1 + eps D) sur [0, 1/3], normalisee (N = 3 xi (1 + eps xi) renormalisee). B = 6, a0(uniforme) = 1.
# Prediction analytique : g = sqrt(a_p g_b) + g_b [C' + kappa ln(1/g_b)],  kappa = - r1/(16 r0^2),  r0 = c, r1 = c eps
import numpy as np
from scipy.optimize import brentq
B, Dm = 6.0, 1/3

def make(eps):
    c = 1/(Dm + eps*Dm**2/2)
    r0, r1 = c, c*eps
    def d(y):  # y - S(y) = y * int rho (1 - D/E) dD, forme fermee sans annulation
        Em = np.hypot(Dm, y)
        I0 = y - y*y/(Dm+Em)                                 # int_0^Dm (1 - D/E)
        I1 = -0.5*Dm*y*y/(Dm+Em) + 0.5*y*y*np.arcsinh(Dm/y)  # int_0^Dm D (1 - D/E)
        return y*(r0*I0 + r1*I1)
    def g(gb):
        y = brentq(lambda y: 2*B*d(y) - gb, 1e-14, 1e3, xtol=1e-18, rtol=1e-14)
        return gb + B*(y - d(y))
    return r0, r1, g

for eps in [0.0, 0.3, -0.3, 1.0]:
    r0, r1, g = make(eps)
    ap = B/(2*r0)
    gbs = np.logspace(-10, -5, 11)*ap
    Y = np.array([(g(x) - np.sqrt(ap*x))/x for x in gbs])
    X = np.log(1/(gbs/ap))
    # ajustement Y = C' + kappa X + c2 sqrt(gb)  (terme suivant)
    A = np.vstack([np.ones_like(X), X, np.sqrt(gbs/ap)]).T
    sol, *_ = np.linalg.lstsq(A, Y, rcond=None)
    print(f"eps={eps:+.1f}: kappa ajuste = {sol[1]:+.6f}, predit -r1/(16 r0^2) = {-r1/(16*r0**2):+.6f} ; "
          f"(g - sqrt(a_p g_b))/g_b de {Y[-1]:.4f} (g_b=1e-5 a_p) a {Y[0]:.4f} (g_b=1e-10 a_p)")
print("Pour eps = 0 on retrouve 5/8 = 0.625 sans logarithme.")
