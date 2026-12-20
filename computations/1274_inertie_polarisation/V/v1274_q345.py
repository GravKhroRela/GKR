# v1274_q345.py -- V, dossier 1274
# Q3 : poles de chi sur le second feuillet (prolongement a travers [2y0, 2E1]).
# Q4 : Omega(y0), inertie M = int N xi^2/(4E^5), M_p = M/p'(y)^2.
# Q5 : echelles physiques, E_c = 3 eV et E_c libre ; condition de causalite.
import numpy as np
from scipy.optimize import brentq
import cmath
class _MP:
    pi = np.pi
    @staticmethod
    def log(z): return cmath.log(complex(z))
    @staticmethod
    def mpc(a, b=0.0): return complex(a) + 1j*b if not isinstance(a, complex) else a + 1j*b
    @staticmethod
    def nstr(z, n): return repr(complex(z)) if isinstance(z, complex) else f"{float(z):.{n}g}"
    @staticmethod
    def findroot(f, z0, tol=1e-14, maxit=200):
        z = complex(z0); dz = 1e-6*(abs(z)+1e-12)
        for _ in range(maxit):
            fz = f(z); d = (f(z+dz) - f(z-dz))/(2*dz)
            step = fz/d
            # pas amorti
            while abs(step) > 0.5*abs(z): step *= 0.5
            z -= step
            if abs(step) < tol*abs(z): return z
        raise RuntimeError("pas de convergence")
mp = _MP()

OUT = "/home/claude/dossiers/1274_inertie_polarisation/V/v1274_q345_out.txt"
lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

def K(y): return np.sqrt(1+9*y**2) - 3*y
def Kp(y): return 9*y/np.sqrt(1+9*y**2) - 3
def E1f(y): return np.sqrt(1/9 + y**2)

def Jphys_c(w, y0):        # w complexe, Im w > 0 ou reel hors coupure
    E1 = E1f(y0)
    return 3/(4*w)*(mp.log(2*E1-w) - mp.log(2*E1+w) + mp.log(2*y0+w) - mp.log(2*y0-w))
def chiinv_II(w, y0, nu=1.0):
    h0 = y0*(1 - nu*K(y0))
    J = Jphys_c(w, y0) + 3/(4*w)*2j*mp.pi      # second feuillet (Im w < 0)
    return h0/y0 + nu*(4*y0**2 - w**2)*J
def chiinv_I_ret(w, y0, nu=1.0):               # retarde, w reel
    return complex(Jfun_ret(w, y0, nu))
def Jfun_ret(w, y0, nu=1.0):
    h0 = y0*(1 - nu*K(y0))
    J = Jphys_c(complex(w, 1e-13*abs(w)), y0)
    return h0/y0 + nu*(4*y0**2 - w**2)*J

def FII(x):   # forme d'echelle (y0 -> 0), x = w/(2y0)
    return 1 + (1 - x**2)/(2*x)*(mp.log(1+x) - mp.log(1-x) + 2j*mp.pi)

P("=== Q3 : forme d'echelle F(x) = chi^-1/(3y0), x = w/2y0 ===")
P("F(0)=2 ; F(x) = 2 - 2x^2/3 + ... ; F(1)=1 (pas de zero au seuil)")
for xr in [0.5, 0.9, 0.99, 1.0-1e-9]:
    Fx = 1 + (1-xr**2)/(2*xr)*np.log((1+xr)/(1-xr))
    P(f"  F({xr}) = {mp.nstr(Fx, 10)}")
for xr in [1.01, 1.5, 3, 10]:
    Fx = 1 + (1-xr**2)/(2*xr)*(np.log((1+xr)/(xr-1)) + 1j*mp.pi)
    P(f"  F_ret({xr}) = {mp.nstr(Fx, 10)}")
roots = []
for g in [1.2-0.5j, 1.5-1j, 2-1.5j, 1.1-0.2j, 3-3j, 1-1j, 0.8-0.8j]:
    try:
        r = mp.findroot(FII, mp.mpc(g)); r = complex(r)
        if r.imag < 0 and all(abs(r-q) > 1e-8 for q in roots): roots.append(r)
    except Exception as e:
        pass
P("Zeros de F_II (second feuillet) trouves :", [f"{r.real:.8f}{r.imag:+.8f}j" for r in roots])

P("\n=== Q3 : pole du modele complet en fonction de y0 (nu=1) ===")
def h_of_y(y): return y*(1-K(y))
def y_of_h(h): return brentq(lambda y: h_of_y(y)-h, 1e-12, 50)
xs = roots[0] if roots else 1.2-0.5j
prev = None
P(" y0        h=g/2B     g/a0       Re w*      -Im w*     Re w*/2y0  -Im w*/2y0  Q=Re/(2|Im|)")
for y0 in [1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.2, 0.3, 0.5, 1.0]:
    guess = prev*(y0/prevy) if prev is not None else 2*y0*xs
    try:
        r = complex(mp.findroot(lambda w: chiinv_II(w, y0), mp.mpc(guess)))
    except Exception:
        r = complex('nan')
    prev, prevy = r, y0
    h = h_of_y(y0)
    P(f" {y0:<8.1e} {h:.3e}  {12*h:.3e}  {r.real:.4e} {-r.imag:.4e} {r.real/(2*y0):.6f}  {-r.imag/(2*y0):.6f}  {r.real/(2*abs(r.imag)):.4f}")

P("\n=== Q3 : reference BCS (nu>1, h=0) : chi^-1 au seuil ===")
for nu in [1.2]:
    y0 = brentq(lambda y: nu*K(y)-1, 1e-9, 10)
    P(f" nu={nu}: y0={y0:.6f}")
    for xr in [0.9, 0.99, 0.999, 0.99999]:
        P(f"   chi^-1(x={xr}) = {complex(Jfun_ret(2*y0*xr, y0, nu)).real:.4e}")
    try:
        r = complex(mp.findroot(lambda w: chiinv_II(w, y0, nu), mp.mpc(2*y0*(1.0-0.01j))))
        P(f"   zero second feuillet le plus proche : w/2y0 = {r/(2*y0):.6f}")
    except Exception as e:
        P("   pas de zero trouve pres du seuil :", e)

P("\n=== Q4 : developpement basse frequence et inertie ===")
def Omega2(y):
    E1 = E1f(y)
    D0 = 1 - K(y) - y*Kp(y)
    M = 1/(2*y) - 3/(4*E1) + y**2/(4*E1**3)    # = int N xi^2/(4E^5)
    return D0/M, D0, M
def M_quad(y, n=4000):
    E1 = E1f(y); x, gw = np.polynomial.legendre.leggauss(n)
    E = 0.5*(E1-y)*x + 0.5*(E1+y); wt = 0.5*(E1-y)*gw*3*E
    return np.sum(wt*(E**2-y**2)/(4*E**5))
def chi_closed_real(w, y0):
    h0 = y0*(1-K(y0)); E1 = E1f(y0)
    J = 3/(4*w)*np.log(abs((2*E1-w)*(2*y0+w)/((2*E1+w)*(2*y0-w))))
    return 1/(h0/y0 + (4*y0**2-w**2)*J)
P(" y0       chi0^-1     M          M_quad     Omega      Omega/y0   Omega_fit(w->0)")
for y0 in [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.3, 1.0]:
    O2, D0, M = Omega2(y0)
    w = 1e-3*y0
    c0 = 1/D0; cw = chi_closed_real(w, y0)
    Ofit = np.sqrt(w**2/(1 - c0/cw))
    P(f" {y0:<8.1e} {D0:.4e}  {M:.4e}  {M_quad(y0):.4e}  {np.sqrt(O2):.4e}  {np.sqrt(O2)/y0:.5f}   {Ofit:.4e}")
P(" Petit y0 : chi0^-1 -> 6 y0, M -> 1/(2 y0), Omega -> 2 sqrt(3) y0 = 3.4641 y0")

P("\n=== Q5 : echelles physiques ===")
hbar = 6.582119569e-16      # eV s
c = 2.99792458e8; kpc = 3.0856775814913673e19; yr = 3.15576e7
sk = np.sqrt(0.1)*kpc
wM = c/sk
P(f" sqrt(kappa) = {sk:.4e} m ; c/sqrt(kappa) = {wM:.4e} s^-1 ; 2 pi sqrt(kappa)/c = {2*np.pi/wM/yr:.1f} ans ; sqrt(kappa)/c = {1/wM/yr:.1f} ans")
Ec = 3.0
P(f" E_c = {Ec} eV : hbar/E_c = {hbar/Ec:.4e} s")
P(" g/a0    y0         2y0        Omega      Re w*      tau=1/Omega[s]  tau_seuil=1/2y0[s]  amort.1/|Im w*|[s]  M_p=M/p'^2   v_front/c(si coh.=kappa*rigidite)  Ec_max causal [eV]")
for g in [1e-4, 1e-3, 1e-2, 0.1, 1, 10]:
    h = g/12; y0 = y_of_h(h)
    O2, D0, M = Omega2(y0); O = np.sqrt(O2)
    r = complex(mp.findroot(lambda w: chiinv_II(w, y0), mp.mpc(2*y0*(xs if y0 < 0.05 else 1.0-0.3j))))
    pp = 6*K(y0) + 6*y0*Kp(y0)
    Mp = M/pp**2
    tau = hbar/(Ec*O)
    Ophys = O*Ec/hbar
    vfront = sk*Ophys/c
    Ecmax = hbar*wM/O
    P(f" {g:<7.0e} {y0:.4e} {2*y0:.4e} {O:.4e} {r.real:.4e}  {tau:.3e}       {hbar/(Ec*2*y0):.3e}          {hbar/(Ec*abs(r.imag)):.3e}         {Mp:.4e}   {vfront:.3e}                  {Ecmax:.3e}")
P(" Temps dynamique galactique 1e8 ans = %.3e s" % (1e8*yr))
for g in [1e-4, 10]:
    y0 = y_of_h(g/12); O = np.sqrt(Omega2(y0)[0])
    P(f"  g/a0={g:g}: E_c pour tau = 1e8 ans : {hbar/(1e8*yr*O):.3e} eV ; pour tau = sqrt(kappa)/c : {hbar*wM/O:.3e} eV ; pour tau = 6500 ans : {hbar/(2*np.pi/wM*O):.3e} eV")

open(OUT, "w").write("\n".join(lines) + "\n")
