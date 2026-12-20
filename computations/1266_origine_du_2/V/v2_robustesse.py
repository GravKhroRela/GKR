# 1266 / V -- v2 : robustesse de la loi aux deformations de la mesure des couches (Q4), nombres de la loi (Q3, Q5)
# Unites : a0 (mesure uniforme) = 1, B = 6.  q = B S(y), g_b = 2B (y - S(y)), g = g_b + q,
# S(y) = int rho(D) y D / sqrt(y^2 + D^2) dD  (rho = densite des couches, masse M = int rho ; criticite <=> M = 1)
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

B = 6.0

class Spectre:
    def __init__(self, nom, rho, Dmax, sing=None):
        self.nom, self.rho, self.Dmax = nom, rho, Dmax
        self.pts = [] if sing is None else sing
        self.M = quad(rho, 0, Dmax, points=self.pts or None, limit=400)[0]
        self.r0 = rho(0.0)
        self.mean = quad(lambda D: D*rho(D), 0, Dmax, points=self.pts or None, limit=400)[0]
        self.m2 = quad(lambda D: D*D*rho(D), 0, Dmax, points=self.pts or None, limit=400)[0]
    def S(self, y):
        return quad(lambda D: self.rho(D)*y*D/np.sqrt(y*y+D*D), 0, self.Dmax, points=self.pts or None,
                    limit=400, epsabs=1e-15, epsrel=1e-12)[0]
    def ymS(self, y):  # y - S, calcule sans annulation : y*int rho (1 - D/E) + y*(1-M)
        f = lambda D: self.rho(D)*y*(1 - D/np.sqrt(y*y+D*D))
        pts = sorted(set([p for p in (self.pts + [min(y, self.Dmax)]) if 0 < p < self.Dmax]))
        return quad(f, 0, self.Dmax, points=pts or None, limit=400, epsabs=1e-18, epsrel=1e-12)[0] + y*(1-self.M)
    def gb_q(self, y):
        d = self.ymS(y)
        S = y - d
        return 2*B*d, B*S
    def g_of_gb(self, gb):
        y = brentq(lambda y: 2*B*self.ymS(y) - gb, 1e-12, 1e6, xtol=1e-15, rtol=1e-13)
        b, q = self.gb_q(y)
        return gb + q
    def pf_inv2(self):
        # partie finie d'Hadamard de int rho D^-2 = int (rho - r0) D^-2 + r0 * (-1/Dmax)
        f = lambda D: (self.rho(D) - self.r0)/D**2
        return quad(f, 0, self.Dmax, points=self.pts or None, limit=400)[0] - self.r0/self.Dmax

def unif(Dm=1/3):
    return Spectre(f"uniforme [0,{Dm:.4g}]", lambda D: 1/Dm, Dm)

def deform(eps):
    c = 1/(1+eps/6)
    return Spectre(f"N=3xi(1+{eps}xi) renormalisee", lambda D: 3*c*(1+eps*D), 1/3)

def dimd(d):
    from scipy.special import gamma
    cd = 2*gamma(d/2)/(np.sqrt(np.pi)*gamma((d-1)/2))
    return Spectre(f"|n.m|/3 en dimension {d}", lambda D: 3*cd*max(1-(3*D)**2, 1e-300)**((d-3)/2), 1/3, sing=[1/3])

def lisse(w):  # coupure adoucie : rho ~ 1/(1+exp((D-1/3)/w)), renormalisee
    f0 = lambda D: 1/(1+np.exp((D-1/3)/w))
    Z = quad(f0, 0, 1/3+40*w, limit=400)[0]
    return Spectre(f"coupure adoucie w={w}", lambda D: f0(D)/Z, 1/3+40*w)

def deux_couches():
    return None

print("=== Verification analytique (mesure uniforme) ===")
U = unif()
for gb in [1e-3, 1e-1, 1, 10]:
    g = U.g_of_gb(gb)
    res = (g-gb)*(2*g-gb)**2 - gb*(4*g-3*gb)
    print(f"g_b={gb:g}: g={g:.10f} ; residu loi rationnelle (g-gN)(2g-gN)^2 - gN(4g-3gN) = {res:.2e}")

def C_num(Sp):
    ap = B/(2*Sp.r0)
    xs = np.array([1e-6, 2e-6, 4e-6, 8e-6])*ap
    vals = [(Sp.g_of_gb(x) - np.sqrt(ap*x))/x for x in xs]
    # extrapolation lineaire en sqrt(x) (terme suivant ~ x^(3/2))
    sx = np.sqrt(xs/ap)
    p = np.polyfit(sx, vals, 2)
    return p[-1]

def tableau(Sp, ref=None):
    ap = B/(2*Sp.r0); asat = B*Sp.mean
    Cf = 0.5 - Sp.pf_inv2()/(8*Sp.r0**2)
    Cn = C_num(Sp)
    I = 72*Sp.m2   # en unites ou B=6 ; invariant d'echelle si rapporte a asat^2 : I/(asat/1)^2 ... ici brut
    out = f"{Sp.nom:34s} M={Sp.M:.6f} rho(0)={Sp.r0:.4f} a_prof={ap:.5f} a_sat={asat:.5f} a_sat/a_prof={asat/ap:.5f} C(formule)={Cf:.5f} C(num)={Cn:.5f}"
    if ref is not None:
        # forme de la RAR : g/g_b en fonction de g_b/a_prof, comparee a la reference
        xs = np.logspace(-3, 3, 61)
        d = [np.log10(Sp.g_of_gb(x*ap)/(ref.g_of_gb(x*ref_ap(ref)) * ap/ref_ap(ref))) for x in xs]
        out += f"  max|dlog g| (a a_prof egal) = {np.max(np.abs(d)):.4f} dex"
    return out

def ref_ap(Sp): return B/(2*Sp.r0)

print("\n=== Q4 : deformations (B fixe) ===")
print(tableau(U))
for Dm in [0.3, 0.4]:
    print(tableau(unif(Dm), U))
for eps in [-1.0, -0.3, 0.3, 1.0, 3.0]:
    print(tableau(deform(eps), U))
for d in [2, 4]:
    print(tableau(dimd(d), U))
for w in [0.01, 0.03]:
    print(tableau(lisse(w), U))

print("\n=== Q4 : deformation NON renormalisee N = 3 xi (1 + eps xi) : la criticite est perdue ===")
for eps in [1e-3, -1e-3, 0.1, -0.1]:
    M = 1 + eps/6
    epsG = 2*(1-M)/M
    print(f"eps={eps:+g}: masse M = {M:.6f}  -> eps_G = 2(1-M)/M = {epsG:+.3e}  (tolerance de la v27 : |eps_G| <~ 1.3e-4)")
# illustration : avec M<1, le regime profond s'arrete (newtonien G(1+1/eps_G)) vers g_b ~ eps_G^2 a0
Sp = Spectre("M=0.999", lambda D: 3*0.999, 1/3)
for gb in [1e-2, 1e-4, 1e-6, 1e-8]:
    g = Sp.g_of_gb(gb); g0 = U.g_of_gb(gb)
    print(f"  g_b={gb:g}: g/g_crit = {g/g0:.5f} ; (g-g_b)/g_b = {(g-gb)/gb:.4g} (newtonien attendu 1/eps_G = {1/(2*(1-0.999)/0.999):.4g})")

print("\n=== Q3/Q5 : le 72 dans la lecture de Dirac (cone pur a coupure nette) ===")
for xm in [1/3, 0.25, 0.5]:
    slope = 1/xm            # criticite : N'(0) xi_m = 1
    intN = slope*xm**2/2
    NL = 2/(intN)**2
    print(f"xi_m={xm:.4f}: N'(0)={slope:.3f}, int N = xi_m/2 = {intN:.5f}, B/a0 = {1/intN:.4f}, N_Lambda = 2(B/a0)^2 = 8/xi_m^2 = {NL:.3f}")
from scipy.special import gamma
for d in [2, 3, 4, 5]:
    mt = gamma(d/2)/(np.sqrt(np.pi)*gamma((d+1)/2))
    print(f"d={d}: Delta=|n.m|/d, <|t|>={mt:.5f}, <Delta>={mt/d:.5f}, N_Lambda = 2 d^2/<|t|>^2 = {2*d*d/mt**2:.3f}")

print("\n=== Q5 : 5/8 = 1/2 (point de Dirac) + 1/8 (bord net de la bande) ===")
Uq = unif()
print("pf<Delta^-2> =", Uq.pf_inv2(), " ; -pf/(8 rho0^2) =", -Uq.pf_inv2()/(8*Uq.r0**2))
print("a_sat/a_prof = 2 N'(0) int N = (N'(0) xi_m)^2 pour un cone pur :", 2*3*(1/6), "=", (3*(1/3))**2)

print("\n=== Q3 : constantes ===")
c = 299792458.0
Mpc = 3.0856775814913673e22
for H, lab in [(57.1, "H_Lambda v27"), (67.4*np.sqrt(0.685), "H0 sqrt(Omega_L), Planck 2018")]:
    Hs = H*1e3/Mpc
    Lam = 3*Hs**2/c**2
    a0 = c**2*np.sqrt(Lam/72)
    Bphys = c**2*np.sqrt(Lam/2)
    print(f"{lab}: H={H:.2f} km/s/Mpc, Lambda={Lam:.3e} m^-2, a0=c^2 sqrt(Lambda/72)={a0:.4e} m/s^2, B=c^2 sqrt(Lambda/2)={Bphys:.4e} = {Bphys/(c*Hs):.4f} cH, bord de bande 2B/3 = {2*Bphys/3:.4e} = 4 a0")
for a0 in [1.132e-10, 1.20e-10]:
    for H, OL in [(67.4, 0.685)]:
        Hs = H*1e3/Mpc; Lam = 3*OL*Hs**2/c**2
        print(f"a0={a0:.3e}: N_Lambda = Lambda c^4/a0^2 = {Lam*c**4/a0**2:.2f}  (Planck H0=67.4, Omega_L=0.685)")
