# v1272_q34.py -- V, dossier 1272 : Q3 (passage sur la ligne) et Q4 (bornes sur theta)
# Unites : a0 = 1, B = 6 a0. g_b = 2B y (1-K), q = B y K. Forme fermee de K (cf. v1272_q12.py).
import numpy as np
from scipy.optimize import brentq
OUT = '/home/claude/dossiers/1272_ligne_polaire_PdB/V/v1272_q34_out.txt'
L = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); L.append(s)
B = 6.0
def lncosh(x):
    x = abs(x)
    if x < 0.5: return np.log1p(2*np.sinh(x/2)**2)   # stable pour x petit
    return x - np.log(2) + np.log1p(np.exp(-2*x))
def omK(nu, th, y):
    # 1 - K ecrit sans soustraction catastrophique : (1 - nu/nu_c) + 3 nu th [lncosh(1/3th) - lncosh(S/th) + lncosh(y/th)]
    if th == 0: return 1 - nu*(np.sqrt(1+9*y*y) - 3*y)
    S = np.sqrt(1/9+y*y); d = (S - 1/3)  # >= 0
    dl = d/th + np.log1p(np.exp(-2*S/th)) - np.log1p(np.exp(-2/(3*th)))   # lncosh(S/th)-lncosh(1/3th)
    return (1 - nu/nuc(th)) + 3*nu*th*(lncosh(y/th) - dl)
def K(nu, th, y):
    if th == 0: return nu*(np.sqrt(1+9*y*y) - 3*y)
    return 3*nu*th*(lncosh(np.sqrt(1/9+y*y)/th) - lncosh(y/th))
def dK(nu, th, y):
    S = np.sqrt(1/9+y*y)
    if th == 0: return nu*(9*y/np.sqrt(1+9*y*y) - 3)
    return 3*nu*(np.tanh(S/th)*y/S - np.tanh(y/th))
def nuc(th): return 1.0 if th == 0 else 1.0/(3*th*lncosh(1/(3*th)))
def gb_of_y(nu, th, y): return 2*B*y*omK(nu, th, y)
def q_of_y(nu, th, y): return B*y*(1-omK(nu, th, y))
def y_of_gb(nu, th, gb):
    return np.exp(brentq(lambda ly: np.log(gb_of_y(nu, th, np.exp(ly))) - np.log(gb), -45, 5, xtol=1e-15, rtol=1e-15))
def q_of_gb(nu, th, gb): return q_of_y(nu, th, y_of_gb(nu, th, gb))
def slope(nu, th, gb):
    y = y_of_gb(nu, th, gb); k = 1-omK(nu, th, y); kp = dK(nu, th, y)
    dg = 2*B*((1-k) - y*kp); dq = B*(k + y*kp)
    return dq/dg * gb/(B*y*k)
# fonctions d'echelle (theta << y, theta << 1/3, K ~ 1) : Gamma = g_b/(2B theta^2)
s_line = lambda w: 1/(1 + w*np.tanh(w)/lncosh(w))            # ligne : Gamma = 3 w lncosh w
s_a    = lambda w: 1/(1 + w*np.tanh(w)/(np.log(2)+lncosh(w)))  # nu=1 : Gamma = 3 w ln(2cosh w)
Gline = lambda w: 3*w*lncosh(w)
Ga    = lambda w: 3*w*(np.log(2)+lncosh(w))

P('=== Q3 : pente locale d ln q / d ln g_b sur la ligne nu = nu_c(theta) ===')
gbs = [1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 4e-5, 1e-4, 1e-3, 1e-2, 1e-1]
hdr = 'g_b/a0     ' + ''.join(f'| th={th:<7g} exact  echelle  ' for th in [1e-4, 1e-3, 1e-2]) + '| th=0'
P(hdr)
for gb in gbs:
    row = f'{gb:<10.1e} '
    for th in [1e-4, 1e-3, 1e-2]:
        n = nuc(th); s = slope(n, th, gb)
        G = gb/(2*B*th**2)
        w = brentq(lambda w: Gline(w) - G, 1e-12, 1e8)
        row += f'| {s:.5f} {s_line(w):.5f} (y/th={y_of_gb(n, th, gb)/th:.3g}) '
    row += f'| {slope(1.0, 0.0, gb):.5f}'
    P(row)
P('variable d echelle : Gamma = g_b/(2B theta^2) = g_b/(12 a0 theta^2) ; w = y/theta ; Gamma = 3 w lncosh w ;')
P('pente = 1/(1 + w tanh w / lncosh w) : 1/3 (w<<1) -> 1/2 - ln2/(4w) (w>>1)')
for s0 in [0.35, 0.40, 0.45, 0.49]:
    w = brentq(lambda w: s_line(w) - s0, 1e-6, 1e6); P(f'  pente {s0} atteinte a w={w:.5f}, Gamma={Gline(w):.5f}')

P('\n=== Q4 : bornes sur theta a g_b = 4e-5 a0 ===')
g0 = 4e-5
q0 = q_of_gb(1.0, 0.0, g0); y0 = y_of_gb(1.0, 0.0, g0)
P(f'theta=0, nu=1 : y={y0:.8e}, q={q0:.8e} a0, sqrt(a0 g_b)={np.sqrt(g0):.8e}, pente={slope(1.0,0.0,g0):.6f}')
kB = 8.617333262e-5
def report(name, th):
    P(f'  {name}: theta_max = {th:.4e} ; k_B T = theta E_c = {th*2.5*1e3:.3g}-{th*3*1e3:.3g} meV '
      f'(T = {th*2.5/kB:.3g}-{th*3/kB:.3g} K pour E_c = 2,5-3 eV)')
# (a) nu = 1
ra = lambda th: q_of_gb(1.0, th, g0)/q0
tha = brentq(lambda t: ra(t) - 0.99, 1e-6, 5e-3, xtol=1e-14)
P('(a) nu = 1 fixe :')
report('q >= 99% de la loi theta=0', tha)
rd = lambda th: q_of_gb(1.0, th, g0)/np.sqrt(g0)
thad = brentq(lambda t: rd(t)/rd(1e-9) - 0.99, 1e-6, 5e-3, xtol=1e-14)
report('variante : q >= 99% de sqrt(a0 g_b) normalise a theta->0', thad)
thas = brentq(lambda t: slope(1.0, t, g0) - 0.55, 1e-6, 5e-3, xtol=1e-14)
report('pente <= 0,55', thas)
wa = brentq(lambda w: np.log1p(np.exp(-2*w))/(2*w) - 0.01, 0.1, 10)
P(f'  analytique [Ca] : ln(1+e^-2w)/(2w) = 0,01 -> w*={wa:.5f}, theta = y0/w* = {y0/wa:.4e}')
wsa = brentq(lambda w: s_a(w) - 0.55, 0.1, 30); P(f'  analytique [Ca] pente 0,55 : w={wsa:.5f}, theta = sqrt(g_b/(12 Gamma)) = {np.sqrt(g0/(12*Ga(wsa))):.4e}')
# monotonie en g_b : ratio et pente a theta = tha pour g_b >= 4e-5
P('  controle : a theta=theta_max(a), q/q0 et pente pour g_b >= 4e-5 :')
for gb in [4e-5, 1e-4, 1e-3, 1e-2, 1e-1]:
    P(f'    g_b={gb:.0e}: q/q0={q_of_gb(1.0, tha, gb)/q_of_gb(1.0, 0.0, gb):.6f} pente={slope(1.0, tha, gb):.5f} (theta=0 : {slope(1.0, 0.0, gb):.5f})')
# (b) sur la ligne
P('(b) nu = nu_c(theta) (sur la ligne) :')
thbs = brentq(lambda t: slope(nuc(t), t, g0) - 0.45, 1e-6, 5e-3, xtol=1e-14)
report('pente >= 0,45', thbs)
rb = lambda th: q_of_gb(nuc(th), th, g0)/q0
thbq = brentq(lambda t: rb(t) - 1.01, 1e-6, 5e-3, xtol=1e-14)
report('|q/q0 - 1| <= 1 %', thbq)
wsb = 5.5*np.log(2); P(f'  analytique [Ca] pente 0,45 : w = 5,5 ln2 = {wsb:.5f}, Gamma={Gline(wsb):.4f}, theta = {np.sqrt(g0/(12*Gline(wsb))):.4e}')
P(f'  analytique [Ca] q a 1 % : dq/q = theta ln2/(2y) -> theta = 0,02 y0/ln2 = {0.02*y0/np.log(2):.4e} ; '
  f'dq = 3 a0 theta ln2 (residuel de nu_c-1 = 3 theta ln2)')
P('  controle : a theta=theta_max(b, pente) :')
for gb in [4e-5, 1e-4, 1e-3, 1e-2]:
    P(f'    g_b={gb:.0e}: q/q0={q_of_gb(nuc(thbs), thbs, gb)/q_of_gb(1.0, 0.0, gb):.6f} pente={slope(nuc(thbs), thbs, gb):.5f}')
P(f'  q(b)-q0 a theta=1e-5, g_b=4e-5 : {q_of_gb(nuc(1e-5),1e-5,g0)-q0:.6e} vs 3 a0 theta ln2 = {3e-5*np.log(2):.6e}')
P(f'Rapport des bornes : (a)/(b,pente) = {tha/thbs:.3f} ; (a)/(b,q) = {tha/thbq:.3f}')
open(OUT, 'w').write('\n'.join(L) + '\n')
