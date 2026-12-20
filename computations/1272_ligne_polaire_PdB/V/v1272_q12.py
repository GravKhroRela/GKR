# v1272_q12.py -- V, dossier 1272 : Q1 (ligne theta_PB(nu)) et Q2 (c(theta), exposants)
# Forme fermee : int_0^{1/3} 3 xi tanh(E/th)/E dxi = 3 th [lncosh(sqrt(1/9+y^2)/th) - lncosh(y/th)]
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
OUT = '/home/claude/dossiers/1272_ligne_polaire_PdB/V/v1272_q12_out.txt'
L = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); L.append(s)

def lncosh(x):
    x = abs(x); return x - np.log(2) + np.log1p(np.exp(-2*x))
def K(nu, th, y):
    if th == 0: return nu*(np.sqrt(1+9*y*y) - 3*y)
    return 3*nu*th*(lncosh(np.sqrt(1/9+y*y)/th) - lncosh(y/th))
def Kquad(nu, th, y):
    f = lambda xi: 3*xi*np.tanh(np.sqrt(xi**2+y**2)/th)/np.sqrt(xi**2+y**2) if (xi > 0 or y > 0) else 0.0
    pts = [p for p in (y, th, 5*th) if 0 < p < 1/3]
    return nu*quad(f, 0, 1/3, epsabs=1e-15, epsrel=1e-14, limit=400, points=pts or None)[0]

P('=== Verification de la forme fermee de K (quadrature scipy, tol 1e-14) ===')
for (nu, th, y) in [(1.0, 1e-2, 0.0), (1.0, 1e-2, 3e-3), (1.2, 5e-2, 0.02), (1.05, 1e-3, 1e-4), (1.0, 0.2, 0.5)]:
    a = K(nu, th, y); b = Kquad(nu, th, y)
    P(f'nu={nu} th={th} y={y}: ferme={a:.15g} quad={b:.15g} ecart rel={abs(a-b)/abs(b):.2e}')

P('\n=== Q1 : ligne theta_PB(nu), K_nu,th(0)=1 <=> 3 nu th lncosh(1/(3th)) = 1 ===')
P('formule : theta_PB = (1-1/nu)/(3 ln2) a des termes O(e^{-2/(3 theta)}) pres')
for nu in [1.001, 1.01, 1.05, 1.1, 1.3, 1.5, 2.0]:
    thn = brentq(lambda t: K(nu, t, 0.0) - 1, 1e-8, 5, xtol=1e-16, rtol=1e-15)
    # verif par quadrature directe
    thq = brentq(lambda t: Kquad(nu, t, 0.0) - 1, thn*0.9, thn*1.1, xtol=1e-15, rtol=1e-13)
    f1 = (1-1/nu)/(3*np.log(2)); fKS = (nu-1)/(3*np.log(2))
    y0 = (nu**2-1)/(6*nu)
    P(f'nu={nu}: th_num={thn:.12e} th_quad={thq:.12e} (1-1/nu)/(3ln2)={f1:.12e} rel={abs(thn-f1)/thn:.2e} ; '
      f'KS (nu-1)/(3ln2) rel={abs(fKS-thn)/thn:.2e} ; y0/th_PB={y0/thn:.8f} vs (nu+1)ln2/2={(nu+1)*np.log(2)/2:.8f}')

P('\n=== Q2 : c(theta) = d K/d(y^2) en y=0 ; forme fermee (3nu/2)[3 tanh(1/(3th)) - 1/th] ===')
for th in [1e-3, 1e-2, 5e-2, 0.2]:
    nu = 1.0
    cf = 1.5*nu*(3*np.tanh(1/(3*th)) - 1/th)
    # c numerique : quadrature directe de d/d(y^2)[tanh(E/th)/E] en y=0 = f'(xi)/(2 xi)
    fp = lambda xi: (1/(th*np.cosh(xi/th)**2)/xi - np.tanh(xi/th)/xi**2)/(2*xi)
    # serie pour xi << th : f'(xi)/(2 xi) = -1/(3 th^3) + 2 xi^2/(15 th^5)
    cn = nu*quad(lambda xi: 3*xi*fp(xi) if xi > 1e-2*th else 3*xi*(-1/(3*th**3) + 2*xi**2/(15*th**5)), 0, 1/3, epsabs=1e-14, epsrel=1e-13, limit=400, points=[th, 5*th] if 5*th < 1/3 else None)[0]
    P(f'th={th}: c_ferme={cf:.12e} c_num={cn:.12e} rel={abs(cf-cn)/abs(cf):.2e} ; -3/(2th)+9/2={-1.5/th+4.5:.12e}')

P('\n=== Q2 : exposants sur la ligne (theta=1e-2) et a l extremite (theta=0) ===')
def line_nu(th): return 1.0/(3*th*lncosh(1/(3*th)))
for th in [1e-2, 1e-3, 0.0]:
    nuc = 1.0 if th == 0 else line_nu(th)
    # delta : y vs g_b sur la ligne (B=6, a0=1)
    ys = np.array([1e-4, 1e-5]) * (1 if th == 0 else th*10)
    gb = 12*ys*(1-np.array([K(nuc, th, y) for y in ys]))
    d = np.log(gb[0]/gb[1])/np.log(ys[0]/ys[1])
    # beta : y0 vs (nu-nuc)
    eps = np.array([1e-4, 1e-5]) * (1 if th == 0 else th)
    y0 = []
    for e in eps:
        nu = nuc*(1+e)
        y0.append(brentq(lambda y: K(nu, th, y)-1, 1e-14, 1.0, xtol=1e-18, rtol=1e-14))
    b = np.log(y0[0]/y0[1])/np.log(eps[0]/eps[1])
    # gamma : chi = 1/(2B(1-K(0))) exact
    g = 1.0
    P(f'th={th}: nu_c={nuc:.12f} ; delta (g_b ~ y^delta) = {d:.6f} ; beta = {b:.6f} ; gamma = 1 (chi=1/(2B(1-nu/nu_c)) exact)')
    if th > 0:
        c = 1.5*nuc*(3*np.tanh(1/(3*th)) - 1/th)
        y = 1e-4*th; gbx = 12*y*(1-K(nuc, th, y)); P(f'   GL : g_b/(12|c|y^3) = {gbx/(12*abs(c)*y**3):.8f}')
        e = 1e-6; nu = nuc*(1+e); yy = brentq(lambda y: K(nu, th, y)-1, 1e-14, 1.0, xtol=1e-20)
        P(f'   GL : y0^2 |c| / (K(0)-1) = {yy**2*abs(c)/(K(nu, th, 0)-1):.8f}')
open(OUT, 'w').write('\n'.join(L) + '\n')
