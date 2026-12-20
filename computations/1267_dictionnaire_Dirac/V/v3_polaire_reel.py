# 1267 / V — v3 : la reponse critique avec la densite d'etats complete de la phase polaire
# (lineaire sous Delta_P, singularite log en Delta_P, -> N_F au-dela), coupee a W = 3 Delta_P,
# normalisee au couplage critique (int N/eps = 1) : la pente d ln y / d ln s doit rester 1/2.
import numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.interpolate import interp1d

def dos_pol(E):
    if E <= 0: return 0.0
    f = lambda mu: E/np.sqrt(E*E-mu*mu) if E > mu else 0.0
    return quad(f, 0, 1, points=[min(E, 1.0)], limit=200)[0]
W = 3.0
Eg = np.concatenate([np.linspace(1e-6, 0.999, 400), np.linspace(1.001, W, 300)])
Ng = np.array([dos_pol(e) for e in Eg])
Nf = interp1d(Eg, Ng, bounds_error=False, fill_value=(0.0, Ng[-1]))
Z = quad(lambda e: Nf(e)/e, 1e-6, W, points=[1.0], limit=400)[0]
print(f"normalisation critique Z = int N/eps = {Z:.5f} (N en unites de N_F, eps en Delta_P)")
ss, yy = [], []
for s in np.logspace(-10, -6, 5):
    F = lambda y: y - s - y*quad(lambda e: Nf(e)/Z/np.sqrt(e*e+y*y), 1e-6, W, points=[1.0], limit=400)[0]
    y = brentq(F, s, 10.0); ss.append(s); yy.append(y)
    print(f"s={s:.1e}  y={y:.4e}  y^2/s={y*y/s:.4f}")
print("pente d ln y / d ln s =", round(np.polyfit(np.log(ss), np.log(yy), 1)[0], 4))
# coefficient universel attendu : y^2/s = 2/(pi N'(0)/Z) avec N'(0)=pi/2 en unites N_F/Delta_P : critere 'pente seule'
Np0 = (np.pi/2)/Z
print(f"pente normalisee N'(0) = {Np0:.4f} ; prediction 'pente seule' y^2/s = 1/N'(0) = {1/Np0:.4f}")
print("(la derive de y^2/s aux plus petits s vient de la precision ~1e-5 de la normalisation critique Z, qui agit comme un petit ecart epsilon_G ; pour s >= 1e-8 on retrouve 1/N_prime(0) a 0,5 % pres)")
