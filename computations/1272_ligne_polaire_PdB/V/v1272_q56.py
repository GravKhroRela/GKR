# v1272_q56.py -- V, dossier 1272 : Q5 (epinglage statique) et Q6 (selection B contre A)
# Unites : a0 = 1, B = 6. F(y) = y^2/2 + nu G_th(y) - y g_b/(2B).
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
OUT = '/home/claude/dossiers/1272_ligne_polaire_PdB/V/v1272_q56_out.txt'
L = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); L.append(s)
Bc = 6.0
def lncosh(x):
    x = abs(x)
    if x < 0.5: return np.log1p(2*np.sinh(x/2)**2)
    return x - np.log(2) + np.log1p(np.exp(-2*x))
def k(th, y):   # K/nu
    if th == 0: return np.sqrt(1+9*y*y) - 3*y
    return 3*th*(lncosh(np.sqrt(1/9+y*y)/th) - lncosh(y/th))
def G(th, y):
    y = abs(y)
    if th == 0: return y**3 - ((1+9*y*y)**1.5 - 1)/27
    # G_th = -th int 3 xi [lncosh(E/th) - lncosh(xi/th)] dxi ; xi dxi = E dE pour le premier terme
    f = lambda xi: 3*xi*(lncosh(np.sqrt(xi*xi+y*y)/th) - lncosh(xi/th))
    pts = [p for p in (y, th) if 0 < p < 1/3]
    return -th*quad(f, 0, 1/3, epsabs=1e-17, epsrel=1e-12, limit=400, points=pts or None)[0]
def F(nu, th, y, gb=0.0): return y*y/2 + nu*G(th, y) - y*gb/(2*Bc)

P('=== Q5 : epinglage statique ===')
P('dF/dnu = G_th(y) <= 0, egalite seulement en y = 0 (G_th strictement decroissante en y^2 : dG/d(y^2) = -k/2 < 0)')
for th in [0.0, 1e-3]:
    for gb in [0.0, 4e-5]:
        rows = []
        for nu in [0.9, 0.99, 1.0, 1.001, 1.01, 1.05, 1.2]:
            r = minimize_scalar(lambda y: F(nu, th, y, gb), bounds=(0, 0.3), method='bounded', options={'xatol': 1e-13})
            ym = r.x if r.fun < F(nu, th, 0.0, gb) else 0.0
            rows.append((nu, ym, F(nu, th, ym, gb), G(th, ym)))
        P(f'theta={th}, g_b={gb}:')
        for nu, ym, fm, gg in rows:
            extra = ''
            if th == 0 and gb == 0 and nu > 1:
                y0 = (nu*nu-1)/(6*nu); extra = f' ; y0 exact={(y0):.6e} ; F_min exact={F(nu,0,y0):.6e} ; -(nu-1)^3/(54 nu^2)={-(nu-1)**3/(54*nu*nu):.6e}'
            P(f'   nu={nu}: y*={ym:.6e} F_min={fm:.6e} dF_min/dnu=G(y*)={gg:.6e}{extra}')
# controle du theoreme de l'enveloppe
nu, th, gb, h = 1.02, 1e-3, 4e-5, 1e-5
def Fmin(nu):
    r = minimize_scalar(lambda y: F(nu, th, y, gb), bounds=(0, 0.3), method='bounded', options={'xatol': 1e-14}); return r.fun, r.x
(fp, _), (fm_, _), (f0, y0) = Fmin(nu+h), Fmin(nu-h), Fmin(nu)
P(f'enveloppe (nu=1.02, theta=1e-3, g_b=4e-5) : dF_min/dnu numerique={(fp-fm_)/(2*h):.8e} ; G(y*)={G(th, y0):.8e}')

P('\n=== Q6 : B (E^2 = xi^2 + y^2) contre A (E^2 = xi^2 + y^2 s^2), s = sin(angle), uniforme sur la sphere ===')
# moyenne sur la sphere : mu = cos ang uniforme sur [0,1], mu = 1 - t^2 (regularise le noeud)
tg, wg = np.polynomial.legendre.leggauss(400); tg = 0.5*(tg+1); wg = 0.5*wg
mu = 1 - tg**2; sg = np.sqrt(1 - mu**2); wmu = 2*tg*wg
avg = lambda h: np.sum(wmu*h(sg))
m1, m2, m3, m4 = avg(lambda s: s), avg(lambda s: s**2), avg(lambda s: s**3), avg(lambda s: s**4)
P(f'<s>={m1:.12f} (pi/4={np.pi/4:.12f}) <s^2>={m2:.12f} (2/3) <s^3>={m3:.12f} (3pi/16={3*np.pi/16:.12f}) <s^4>={m4:.12f} (8/15={8/15:.12f})')
cA = m3/m2**1.5
P(f'coefficient cubique relatif a norme L2 fixee : c_A = <s^3>/<s^2>^1.5 = {cA:.12f} ; 27 pi/(32 sqrt6) = {27*np.pi/(32*np.sqrt(6)):.12f}')
for name, nrm in [('L1 (<|s|> y_A = y_B)', m1), ('L2 (<s^2>^1/2 y_A = y_B) [protocole]', np.sqrt(m2)),
                  ('L3', m3**(1/3)), ('L4', m4**0.25), ('sup (y_A = y_B)', 1.0)]:
    P(f'  normalisation {name}: cubique A/B = <s^3>/n^3 = {m3/nrm**3:.6f} -> {"B" if m3/nrm**3 > 1 else ("egal" if abs(m3/nrm**3-1)<1e-12 else "A")}')
sig = np.sqrt(m2)
def FA(nu, th, Y, gb=0.0):
    return Y*Y/2 + nu*avg(lambda s: np.array([G(th, Y*x/sig) for x in s])) - Y*gb/(2*Bc)
def FA0(nu, Y):  # theta = 0, vectorise
    s = sg*Y/sig; Gv = s**3 - ((1+9*s*s)**1.5 - 1)/27
    return Y*Y/2 + nu*np.sum(wmu*Gv)
P('theta=0, nu=1, sans source, norme L2 fixee Y : F_A/F_B et (F_A - F_B)/Y^3')
for Y in [1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0]:
    fa, fb = FA0(1.0, Y), F(1.0, 0.0, Y)
    P(f'  Y={Y:g}: F_B={fb:.10e} F_A={fa:.10e} F_A/F_B={fa/fb:.8f} (F_A-F_B)/Y^3={(fa-fb)/Y**3:.6e}')
P('Jensen (F convexe en u = y^2 pour tout nu >= 0, theta >= 0) : controle F_A - F_B >= 0 sur une grille')
mn = np.inf
for nu in [0.5, 1.0, 1.1, 2.0]:
    for th in [0.0, 1e-3, 3e-2]:
        for Y in [1e-3, 1e-2, 0.1, 0.5]:
            fa = FA0(nu, Y) if th == 0 else FA(nu, th, Y); fb = F(nu, th, Y)
            mn = min(mn, (fa-fb)/abs(fb) if fb != 0 else fa-fb)
P(f'  min relatif (F_A - F_B)/|F_B| sur la grille = {mn:.4e} (>0 : B toujours plus bas)')
# avec source (theta=0, nu=1) : minimum, q, pente profonde
def kA(th, Y): return avg(lambda s: (s*s/m2)*np.array([k(th, Y*x/sig) for x in s]))
def kA0(Y):
    s = sg*Y/sig; return np.sum(wmu*(sg**2/m2)*(np.sqrt(1+9*s*s) - 3*s))
gbA = lambda Y: 2*Bc*Y*(1 - kA0(Y)); qA = lambda Y: Bc*Y*kA0(Y)
gbB = lambda y: 2*Bc*y*(1 - k(0, y)); qB = lambda y: Bc*y*k(0, y)
P('avec source (theta=0, nu=1) : q_A/q_B a g_b fixe, et F_min')
for gb in [1e-8, 1e-6, 4e-5, 1e-3, 1e-1, 10.0, 1e3]:
    YA = np.exp(brentq(lambda l: np.log(gbA(np.exp(l))/gb), -40, 12)); YB = np.exp(brentq(lambda l: np.log(gbB(np.exp(l))/gb), -40, 12))
    h = 1e-4
    sl = np.log(qA(YA*(1+h))/qA(YA*(1-h)))/np.log(gbA(YA*(1+h))/gbA(YA*(1-h)))
    P(f'  g_b={gb:.0e}: q_A/sqrt(g_b)={qA(YA)/np.sqrt(gb):.6f} q_B/sqrt(g_b)={qB(YB)/np.sqrt(gb):.6f} q_A/q_B={qA(YA)/qB(YB):.6f} '
      f'pente_A={sl:.5f} F_min A={FA0(1.0,YA)-YA*gb/12:.6e} B={F(1.0,0,YB,gb):.6e} ; q_A (a0)={qA(YA):.6f}')
P(f'  predictions : 1/sqrt(c_A) = {1/np.sqrt(cA):.6f} (profond) ; <s>/<s^2>^1/2 = {m1/sig:.6f} (champ fort, q_A -> a0 <s>/sigma)')
# bonus : scenario (a) (nu=1) pour la reponse A : borne a 99 % a g_b = 4e-5
g0 = 4e-5
def qA_th(th, gb):
    gbf = (lambda Y: 2*Bc*Y*(1 - kA(th, Y))) if th > 0 else gbA
    YA = np.exp(brentq(lambda l: np.log(gbf(np.exp(l))/gb), -30, 3, xtol=1e-13))
    return Bc*YA*(kA(th, YA) if th > 0 else kA0(YA))
qa0 = qA_th(0, g0)
tA = brentq(lambda t: qA_th(t, g0)/qa0 - 0.99, 1e-5, 2e-3, xtol=1e-10)
P(f'reponse A, scenario (a) : q_A >= 99 % de sa loi theta=0 a g_b=4e-5 -> theta <= {tA:.4e}')
for t in [1e-4, 2e-4, 3e-4]:
    P(f'   theta={t:.0e}: 1 - q_A/q_A0 = {1-qA_th(t, g0)/qa0:.4e} ; [Ca] 0,1123 (theta/Y)^5 avec Y=1,013e-3 : {0.1123*(t/1.0134e-3)**5:.4e}')
open(OUT, 'w').write('\n'.join(L) + '\n')
