# 1266 / V -- v1 : reconstruction de la mesure des couches (Q1) et distributions geometriques (Q2)
# Usage : python3 v1_mesure_distributions.py   (numpy, scipy)
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize

rng = np.random.default_rng(1266)
NMC = 2_000_000

def iso(n, d=3):
    v = rng.standard_normal((n, d))
    return v / np.linalg.norm(v, axis=1)[:, None]

print("=== Q1 : energie d'un rotor de couche Delta (minimisation directe sur la 3-sphere) ===")
# S=(d,z) in R^4, |S|=Delta ; E = 1/2|y-d|^2 + 1/2(Delta-z)^2 ; y = (y,0,0)
def e_num(Delta, y):
    def E(ang):  # parametrisation : d = Delta*sin(a)*(1,0,0) , z = Delta*cos(a) (le minimum est dans ce plan)
        a = ang[0]
        d = Delta*np.sin(a); z = Delta*np.cos(a)
        return 0.5*(y-d)**2 + 0.5*(Delta-z)**2
    r = minimize(E, [0.3], method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-16))
    return r.fun
for D, y in [(0.1, 0.05), (0.3, 0.2), (0.05, 0.4)]:
    ex = 0.5*(np.sqrt(D**2+y**2)-D)**2
    print(f"Delta={D}, y={y}: num={e_num(D,y):.12e}  formule={ex:.12e}")
# decomposition : e = y^2/2 + Delta*(Delta - sqrt(Delta^2+y^2))  -> poids 'Delta' = longueur du pseudo-spin
D, y = 0.2, 0.13
print("identite e = y^2/2 + Delta(Delta-E):", 0.5*(np.sqrt(D**2+y**2)-D)**2, 0.5*y**2 + D*(D-np.sqrt(D**2+y**2)))

# Generalisation : sphere de rayon R centree a la hauteur h (tangence <=> R = h)
# e = 1/2 (sqrt(y^2+h^2) - R)^2 ; terme en y^2 : (1/2)(1 - R/h) y^2
for R, h in [(0.2, 0.2), (0.15, 0.2), (0.25, 0.2)]:
    yy = 1e-4
    e = 0.5*(np.sqrt(yy**2+h**2)-R)**2 - 0.5*(h-R)**2
    print(f"R={R}, h={h}: coefficient y^2 numerique = {e/yy**2:.6f} ; (1-R/h)/2 = {(1-R/h)/2:.6f}")

print("\n=== Q1 : faisceau uniforme -> G~(y) et N(xi)=3 xi ===")
def Gt(y): return y**3 - ((1+9*y**2)**1.5 - 1)/27
for yv in [0.01, 0.1, 0.5, 2.0]:
    num = quad(lambda D: 3*D*(D-np.sqrt(D**2+yv**2)), 0, 1/3, epsabs=1e-14)[0]
    print(f"y={yv}: 3*int Delta(Delta-E) = {num:.12e} ; G~ = {Gt(yv):.12e}")
print("int_0^1/3 N/xi =", quad(lambda x: 3.0, 0, 1/3)[0], " (= masse de la mesure des couches)")
print("int_0^1/3 N    =", quad(lambda x: 3*x, 0, 1/3)[0], " (= <Delta> = 1/6)")

print("\n=== Q2 : distributions (Monte Carlo, N =", NMC, ") ===")
n = iso(NMC); m = iso(NMC); e3 = np.array([0, 0, 1.0])
cases = {}
cases["|n.e| (axe fixe, Archimede)"] = np.abs(n @ e3)
cases["|n.m| (deux directions isotropes)"] = np.abs(np.sum(n*m, axis=1))
cases["|P_plan n| = sin(theta) (projection sur un plan)"] = np.sqrt(1 - (n @ e3)**2)
cases["|n x m| (sinus de l'angle mutuel)"] = np.linalg.norm(np.cross(n, m), axis=1)
w4 = iso(NMC, 4)
cases["|P_plan n|, n isotrope sur S^3 (R^4)"] = np.linalg.norm(w4[:, :2], axis=1)
u2 = rng.random((NMC, 2))*2-1
inside = np.sum(u2**2, axis=1) <= 1
cases["rayon d'un point uniforme du disque (cone de Dirac 2D)"] = np.linalg.norm(u2[inside], axis=1)
bins = np.linspace(0, 1, 11)
for k, x in cases.items():
    h, _ = np.histogram(x, bins=bins, density=True)
    print(f"{k:58s} dens. par dixieme: " + " ".join(f"{v:5.2f}" for v in h))

# loi de Lambert : |n.e| ponderee par |n.e| (flux d'un champ de directions isotrope a travers un plan)
t = np.abs(n @ e3)
h, _ = np.histogram(t, bins=bins, weights=t, density=True)
print(f"{'|n.e| pondere par |n.e| (flux, loi de Lambert)':58s} dens. par dixieme: " + " ".join(f"{v:5.2f}" for v in h))
print("attendu 2t aux centres :", " ".join(f"{2*c:5.2f}" for c in 0.5*(bins[1:]+bins[:-1])))

print("\n=== Q2 : densite de |t| = |n.e| en dimension d : c_d (1-t^2)^((d-3)/2) ===")
from scipy.special import gamma
for d in [2, 3, 4, 5]:
    cd = 2*gamma(d/2)/(np.sqrt(np.pi)*gamma((d-1)/2))
    rho0 = cd
    mean = quad(lambda s: s*cd*(1-s*s)**((d-3)/2), 0, 1)[0]
    x = np.abs(iso(400000, d)[:, 0])
    print(f"d={d}: rho(0)={rho0:.5f}  <|t|>={mean:.5f} (MC {x.mean():.5f})  a_sat/a_prof=2 rho(0)<|t|>={2*rho0*mean:.6f}"
          f"  [8/pi^2={8/np.pi**2:.6f}, 32/3pi^2={32/(3*np.pi**2):.6f}]")

print("\n=== Q2 : exposant p de N ~ xi^p pres de 0 selon la variable choisie (N = xi * rho(xi)) ===")
for k, x in cases.items():
    D = x/3
    # pente log-log de la fonction de repartition de Delta pres de 0 : P(Delta<e) ~ e^k  =>  rho ~ e^(k-1), N ~ e^k
    e1, e2 = 2e-2, 1e-1
    P1, P2 = np.mean(D < e1/3), np.mean(D < e2/3)
    k_ = np.log(P2/P1)/np.log(e2/e1) if P1 > 0 else np.nan
    print(f"{k:58s} P(Delta<e)~e^{k_:.2f}  => N ~ xi^{k_:.2f} => reponse ~ g_b^(1/{k_+1:.2f})")

print("\n=== Q2 : phase polaire (3He) : gap Delta0|cos th|, Delta0 = 1/3 ===")
D0 = 1/3
th_gap = D0*np.abs(n @ e3)
h, _ = np.histogram(th_gap, bins=np.linspace(0, 1/3, 7), density=True)
print("distribution des gaps polaires sur [0,1/3] :", " ".join(f"{v:.3f}" for v in h), " (=3 : mesure des couches de la v27)")
# DOS des quasi-particules de la phase polaire : N_pol(E)/N_F = <Re E/sqrt(E^2-Delta(n)^2)>
def Npol(E):
    if E <= D0:
        return E/D0*np.pi/2
    return E/D0*np.arcsin(D0/E)
def Npol_num(E):
    f = lambda D: 3*E/np.sqrt(E**2-D**2)
    return quad(f, 0, min(E, D0), limit=200)[0]
for E in [0.01, 0.1, 0.3, 0.5, 2.0]:
    print(f"E={E}: N_pol num={Npol_num(E):.6f}  analytique={Npol(E):.6f}  ; N_GKR(E)={3*E if E<=1/3 else 0:.6f}  rapport pol/GKR (E<1/3) = {Npol(E)/(3*E) if E<=1/3 else float('nan'):.6f}")
print("int_0^X N_pol/E dE diverge en ln X (fond de metal normal) : ", [round(quad(lambda E: Npol(E)/E, 1e-9, X, limit=400)[0], 4) for X in (1, 10, 100)])

print("\n=== Q2 : transformee d'Abel de N (A de la v27) ===")
for E in [0.05, 0.2, 1/3]:
    A = quad(lambda D: 3*D/np.sqrt(E**2-D**2), 0, E, limit=200)[0]
    print(f"E={E:.4f}: A(E^2) = int N/sqrt(E^2-xi^2) = {A:.6f}  (3E = {3*E:.6f})")
