# v1275_loi.py -- Q3 : loi GKR avec decalage transverse w (beta = pi/2), noyau P3 exact
# Verifie : (i) loi w=0 = fonction "simple" ? (ii) 1-K_w(0) vs (2/pi)arctan(3w) ;
# (iii) forme fermee petit-w dK = (6w/pi) h(y/w) ; (iv) seuil g_b* (1 %) ; (v) regime sous-critique.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
OUT = '/home/claude/dossiers/1275_effet_volovik/V/v1275_loi_out.txt'
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); lines.append(s)

a0 = 1.0; B = 6*a0
def K0(y):  # forme fermee w=0
    return 3*(np.sqrt(1/9 + y*y) - y)

def Kw(y, w):  # noyau exact du dossier 1273 (beta = pi/2)
    def f(c):
        E = np.sqrt((c/3)**2 + y*y); s = np.sqrt(max(1-c*c, 0.0)); ws = w*s
        occ = 1.0 if (ws <= 0 or E >= ws) else 1 - (2/np.pi)*np.arccos(E/ws)
        return (c/3)/E*occ
    if w <= 0: return K0(y)
    # point de rupture : E = w sin(theta)  ->  c_m^2 = (w^2-y^2)/(w^2+1/9)
    pts = []
    if w > y: pts = [np.sqrt((w*w - y*y)/(w*w + 1/9))]
    return quad(f, 0, 1, points=pts or None, limit=400, epsabs=1e-14, epsrel=1e-12)[0]

def h(a):
    a = np.minimum(a, 1.0)
    return np.sqrt(1 - a*a) - a*np.arccos(a)
def dK_closed(y, w):
    return 6*w/np.pi*h(y/w) if y < w else 0.0

def law(y, w):  # renvoie (g_b, g_obs) avec g_obs = g_b + q
    K = Kw(y, w); gb = 2*B*y*(1 - K); q = B*y*K
    return gb, gb + q
def gobs_law0(gb):
    y = brentq(lambda y: 2*B*y*(1 - K0(y)) - gb, 1e-14, 1e6)
    return gb + B*y*K0(y)

P('# (i) loi w=0 contre fonction simple g = g_b/2 + sqrt(g_b^2/4 + a0 g_b)')
for gb in [1e-6, 1e-4, 1e-2, 1, 100]:
    g = gobs_law0(gb); gs = gb/2 + np.sqrt(gb*gb/4 + gb)
    P(f'g_b={gb:.0e}  g_GKR={g:.10e}  g_simple={gs:.10e}  ecart rel={g/gs-1:.2e}')

P('\n# (ii) 1-K_w(0) exact contre (2/pi)arctan(3w) et 6w/pi ; eps_G(1273) = (4/pi)arctan(3w)')
for w in [1e-4, 1e-3, 1e-2, 0.1, 0.3]:
    d = 1 - Kw(1e-12, w)
    P(f'w={w:.0e}  1-K_w(0)={d:.8e}  (2/pi)atan(3w)={2/np.pi*np.arctan(3*w):.8e}  6w/pi={6*w/np.pi:.8e}')

P('\n# (iii) dK exact contre forme fermee (6w/pi) h(y/w)')
for w in [1e-3, 2e-3]:
    for a in [0, 0.25, 0.5, 0.8, 0.9, 0.99, 1.2]:
        y = a*w; de = Kw(y, w) - K0(y)
        P(f'w={w:.0e} y/w={a:4.2f}  -dK_exact={-de:.6e}  closed={dK_closed(y,w):.6e}')

P('\n# (iv) seuil g_b* (|g_obs/g_law - 1| = 1 %) ; analytique faible champ : t^(3/2) = 0.01*3pi/(2 sqrt2)')
t = (0.01*3*np.pi/(2*np.sqrt(2)))**(2/3)
P(f'analytique : y*/w = {1-t:.4f}, g_b*/a0 = 36 (y*/w)^2 w^2 = {36*(1-t)**2:.3f} w^2')
def dev(y, w):
    gb, g = law(y, w); return g/gobs_law0(gb) - 1, gb
c = 2.99792458e5
for lab, w in [('v/c, 600', 600/c), ('v/3c, 600', 200/c), ('v/c, 50', 50/c), ('v/3c, 50', 50/3/c),
               ('1e-3', 1e-3), ('1e-4', 1e-4)]:
    ys = brentq(lambda y: dev(y, w)[0] + 0.01, 0.3*w, w)
    gbs = dev(ys, w)[1]
    P(f'w={w:.4e} ({lab}) : y*/w={ys/w:.4f}  g_b*={gbs:.4e} a0  g_b*/w^2={gbs/w**2:.3f}')

P('\n# (v) regime sous-critique : g_obs/g_b -> 1 + pi/(12 w)(1 - 6w/pi)/(1)... comparaison')
for w in [1e-3, 2e-3]:
    for a in [1e-3, 1e-2, 0.1, 0.5, 0.9, 1.0, 1.5]:
        y = a*w; gb, g = law(y, w); gl = gobs_law0(gb)
        P(f'w={w:.0e} y/w={a:6.3f} g_b={gb:.3e} g_obs/g_b={g/gb:9.3f} [1+pi(1-6w/pi)/(12w)={1+np.pi*(1-6*w/np.pi)/(12*w):9.3f}] log10(g/g_law)={np.log10(g/gl):+.4f}')

open(OUT, 'w').write('\n'.join(lines) + '\n')
