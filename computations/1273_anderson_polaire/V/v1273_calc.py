# v1273_calc.py -- V, dossier 1273 : Anderson polaire traduit dans la GKR
# Unites : couches xi in [0,1/3], N(xi)=3 xi, a0=1, B=6. eps_G = 2[1-K(0)].
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gamma as Gf

OUT = "/home/claude/dossiers/1273_anderson_polaire/V/v1273_calc_out.txt"
L = []
def P(*a):
    s = " ".join(str(x) for x in a); L.append(s); print(s)

B = 6.0; EPSMAX = 1.3e-4; G0 = 4e-5
K0 = lambda y: np.sqrt(1 + 9*y*y) - 3*y

# ---------------- calibration du critere 99 % (modele nu de la v28) -------------
def solve_y(g, Kf):
    f = lambda y: 2*B*y*(1 - Kf(y)) - g
    return brentq(f, 1e-14, 2.0, xtol=1e-18, rtol=1e-14, maxiter=500)
def q_of(g, Kf, nu=1.0):
    y = solve_y(g, lambda t: nu*Kf(t)); return B*y*nu*Kf(y)
q0 = q_of(G0, K0)
nu = 1/(1 + EPSMAX/2)
P("== Calibration : q0(4e-5) =", q0, " sqrt(g) =", np.sqrt(G0))
P("   modele nu, eps_G=1.3e-4 : q/q0 =", q_of(G0, K0, nu)/q0)

def ratio(Kf, g=G0):
    return q_of(g, Kf)/q_of(g, K0)

# ---------------- P1 : Abrikosov-Gor'kov --------------------------------------
P("\n== P1 : AG, noyau par couche (1/pi) Int dw 1/((|w|+Gam)^2+xi^2) = (2/(pi xi)) arctan(xi/Gam)")
def K1_closed(G):
    return (6/np.pi)*((1/3)*np.arctan(1/(3*G)) - (G/2)*np.log1p(1/(9*G*G)))
def epsG1_closed(G):
    return (4/np.pi)*np.arctan(3*G) + (6*G/np.pi)*np.log1p(1/(9*G*G))
def epsG1_lead(G):
    return (12*G/np.pi)*(1 + np.log(1/(3*G)))
def K1_numeric(G):
    # double integrale independante : xi puis omega (Matsubara T=0)
    def inner(w):
        a = w + G
        # Int_0^{1/3} 3 xi /(a^2+xi^2) dxi, faite numeriquement
        return quad(lambda x: 3*x/(a*a + x*x), 0, 1/3, epsabs=0, epsrel=1e-13, limit=200)[0]
    tot = 0.0
    edges = [0, G, 10*G, 1e-3, 1e-2, 0.1, 1, 10, 100]
    edges = sorted(set([e for e in edges if e >= 0]))
    for a, b in zip(edges[:-1], edges[1:]):
        tot += quad(inner, a, b, epsabs=0, epsrel=1e-12, limit=200)[0]
    tot += quad(inner, 100, np.inf, epsabs=0, epsrel=1e-12, limit=200)[0]
    return (2/np.pi)*tot
for G in [1e-3, 1e-4, 1e-5]:
    Kn = K1_numeric(G); Kc = K1_closed(G)
    en = 2*(1 - Kn); ec = epsG1_closed(G)
    P(f"  Gam={G:.0e}: eps_G num={en:.10e} ferme={ec:.10e} rel={abs(en/ec-1):.2e}  lead={epsG1_lead(G):.6e} lead/exact={epsG1_lead(G)/ec:.8f}")
    NG0 = (3*G/(2*np.pi))*np.log1p(1/(9*G*G))
    P(f"           N(0) induite = {NG0:.6e} ;  (3G/pi)ln(1/3G) = {(3*G/np.pi)*np.log(1/(3*G)):.6e} ; eps_G/N(0) = {ec/NG0:.4f}")
Gmax = brentq(lambda G: epsG1_closed(G) - EPSMAX, 1e-12, 1e-3, xtol=1e-20, rtol=1e-13)
P(f"  Gam_max (|eps_G|=1.3e-4) = {Gmax:.6e}  ; eps_G lead(Gmax)={epsG1_lead(Gmax):.6e}")
# loi profonde : noyau AG naif a y fini [Ca]
def K1y(y, G):
    f = lambda x: 3*x*(2/(np.pi*np.hypot(x, y)))*np.arctan(np.hypot(x, y)/G)
    pts = sorted(set([min(1/3, max(1e-15, t)) for t in (y, G, 10*y, 10*G)]))
    return quad(f, 0, 1/3, points=pts, epsabs=0, epsrel=1e-12, limit=400)[0]
P(f"  controle K1y(1e-9,G)=K1_closed: {K1y(1e-9,1e-4):.10f} vs {K1_closed(1e-4):.10f}")
for G in [Gmax, 1e-5]:
    P(f"  Gam={G:.3e}: q/q0(4e-5) = {ratio(lambda y: K1y(y, G)):.6f}")
G99 = brentq(lambda lg: ratio(lambda y: K1y(y, 10**lg)) - 0.99, -8, -3, xtol=1e-6)
P(f"  Gam tel que q/q0(4e-5)=0.99 (noyau AG naif a y fini) = {10**G99:.4e}")
# variante Anderson (vertex complet : seule la densite d'etats est lissee)
P("  Variante Anderson (N lisse par la lorentzienne, noyau 1/|xi'|) : K(y) diverge en ln(1/y)")
def Nsm(xp, G):
    return quad(lambda x: 3*x*(G/np.pi)/((xp - x)**2 + G*G), 0, 1/3, points=[min(max(xp,0),1/3)], epsabs=0, epsrel=1e-11, limit=300)[0]
G = 1e-4
for y in [1e-6, 1e-9, 1e-12]:
    f = lambda xp: Nsm(xp, G)/np.hypot(xp, y)
    Kv = quad(f, -2, 2, points=[-G, 0, G, 1/3], limit=800, epsabs=0, epsrel=1e-9)[0]
    P(f"   Gam=1e-4, y={y:.0e}: K_Anderson = {Kv:.6f}")
P(f"   N_lisse(0) = {Nsm(0,G):.6e} ; pente attendue dK/dln(1/y) = 2 N(0) = {2*Nsm(0,G):.6e}")

# ---------------- P2 : Zeeman -------------------------------------------------
P("\n== P2 : decalage +-h, T=0, noyau Int_{E>h} N/E")
def K2y_closed(y, h):
    return K0(y) if y >= h else np.sqrt(1 + 9*y*y) - 3*h
def K2y_num(y, h):
    lo = np.sqrt(max(h*h - y*y, 0.0))
    return quad(lambda x: 3*x/np.hypot(x, y), lo, 1/3, epsabs=0, epsrel=1e-13, limit=200)[0]
for h in [1e-3, 1e-4, 1e-5]:
    en = 2*(1 - K2y_num(0.0, h)); P(f"  h={h:.0e}: eps_G num={en:.10e}  6h={6*h:.10e} rel={abs(en/(6*h)-1):.2e} ; N(0) induite = 3h = {3*h:.1e}")
for (y, h) in [(5e-4, 1e-3), (2e-3, 1e-3), (1e-5, 1e-4)]:
    P(f"  K2(y={y},h={h}) num={K2y_num(y,h):.12f} ferme={K2y_closed(y,h):.12f}")
hmax = EPSMAX/6
P(f"  h_max (|eps_G|=1.3e-4) = {hmax:.6e}")
y0 = solve_y(G0, K0)
P(f"  y(4e-5) non perturbe = {y0:.6e}  -> loi profonde intacte a 4e-5 a0 tant que h < y0")
h99 = brentq(lambda h: ratio(lambda y: K2y_closed(y, h)) - 0.99, y0*0.5, 0.05, xtol=1e-12)
P(f"  h tel que q/q0(4e-5)=0.99 : {h99:.6e} (= {h99/y0:.3f} y0)")

# ---------------- P3 : Doppler ------------------------------------------------
P("\n== P3 : Doppler w = v . k (k unitaire), blocage si |u|/3 < |w| ; u = k.m")
def epsG3_closed(v, beta):
    r = 3*v
    c = (1 - r*r)/np.sqrt((1 + r*r)**2 - 4*r*r*np.cos(beta)**2)
    return (2/np.pi)*np.arccos(np.clip(c, -1, 1))
def blocked_measure_u(v, beta, phi, n=4001):
    # mesure (sur u in [-1,1]) de {|u|/3 < |w|}, par grille + racines (independant de la geometrie des lunules)
    cb, sb, cp = np.cos(beta), np.sin(beta), np.cos(phi)
    f = lambda u: (u/3)**2 - (v*(cb*u + sb*np.sqrt(max(1-u*u, 0))*cp))**2
    us = np.concatenate([-np.logspace(0, -12, n//2)[::-1][::-1], [0.0], np.logspace(-12, 0, n//2)])
    us = np.unique(np.clip(us, -1, 1))
    fs = np.array([f(u) for u in us])
    roots = [us[0]]
    for i in range(len(us)-1):
        if fs[i] == 0: continue
        if fs[i]*fs[i+1] < 0:
            roots.append(brentq(f, us[i], us[i+1], xtol=1e-17, rtol=1e-15))
    roots.append(us[-1])
    m = 0.0
    for a, b in zip(roots[:-1], roots[1:]):
        if f(0.5*(a+b)) < 0: m += b - a
    return m
def epsG3_num(v, beta):
    I = quad(lambda ph: blocked_measure_u(v, beta, ph), 0, np.pi, epsabs=0, epsrel=1e-10, limit=200)[0]
    frac = I/np.pi/2.0     # (1/2) Int du  x  (1/pi) Int_0^pi dphi
    return 2*frac
for beta in [np.pi/2, np.pi/4, 0.0]:
    for v in [1e-3, 1e-4, 1e-5]:
        en = epsG3_num(v, beta); ec = epsG3_closed(v, beta); lead = 12*v*np.sin(beta)/np.pi
        rel = abs(en/ec - 1) if ec > 0 else abs(en)
        P(f"  beta={beta:.4f} v={v:.0e}: eps_G num={en:.10e} ferme={ec:.10e} rel/abs={rel:.2e} lead 12 v sinb/pi={lead:.10e}")
P(f"  v//m au-dela du seuil : eps_G(v=0.34,beta=0) ferme={epsG3_closed(0.34,0.0):.4f}")
vmax = brentq(lambda v: epsG3_closed(v, np.pi/2) - EPSMAX, 1e-12, 1e-2, xtol=1e-20, rtol=1e-13)
P(f"  v_max (v perp m) = {vmax:.6e} ; pi*1.3e-4/12 = {np.pi*EPSMAX/12:.6e}")
P(f"  v_max(beta) = v_max/sin(beta) au premier ordre ; v_max(beta=pi/4) = {brentq(lambda v: epsG3_closed(v, np.pi/4)-EPSMAX,1e-12,1e-2,xtol=1e-20):.6e}")
P(f"  N(0) induite (v perp m) = 6v/pi ; en unites N_F : (pi/2)(6v/pi) = 3v = v_s/c (Autti)")
# loi profonde (v perp m) : K_v(y) = K0(y) - 3 <(v|cos phi| - y)_+>  [Ca : sqrt(1-u^2)->1]
def K3y(y, v):
    if y >= v: return K0(y)
    return K0(y) - 3*(2/np.pi)*(np.sqrt(v*v - y*y) - y*np.arccos(y/v))
# controle de K3y par integration 2D directe (y fini)
def K3y_num(y, v):
    def inner(ph):
        c = abs(np.cos(ph))
        f = lambda u: (u/3)/np.sqrt((u/3)**2 + y*y) * (1.0 if np.sqrt((u/3)**2 + y*y) > v*np.sqrt(1-u*u)*c else 0.0)
        # bord : (u/3)^2 + y^2 = v^2 (1-u^2) c^2
        s2 = (v*v*c*c - y*y)/(1/9 + v*v*c*c)
        a = np.sqrt(s2) if s2 > 0 else 0.0
        return quad(lambda u: (u/3)/np.sqrt((u/3)**2 + y*y), a, 1, epsabs=0, epsrel=1e-12)[0]
    return quad(inner, 0, np.pi/2, epsabs=0, epsrel=1e-11, limit=200)[0]*(2/np.pi)
for (y, v) in [(1e-4, 1e-3), (5e-4, 1e-3), (1e-5, 3e-5)]:
    a, b = K3y_num(y, v), K3y(y, v)
    P(f"  K3(y={y},v={v}): 2D={a:.12f} formule={b:.12f} ecart(1-K)rel={abs((1-a)/(1-b)-1):.2e}")
v99 = brentq(lambda v: ratio(lambda y: K3y(y, v)) - 0.99, y0*0.5, 0.05, xtol=1e-12)
P(f"  v tel que q/q0(4e-5)=0.99 (v perp m) : {v99:.6e} (= {v99/y0:.3f} y0)")

# ---------------- domaines ou la loi profonde cede (1 %) aux amplitudes bornes -------
P("\n== g_b ou q/q0 = 0.99 aux amplitudes bornes (eps_G = 1.3e-4)")
def g1(Kf):
    return 10**brentq(lambda lg: ratio(Kf, 10**lg) - 0.99, -14, -1, xtol=1e-8)
P(f"  modele nu   : g_1% = {g1(lambda y: (1/(1+EPSMAX/2))*K0(y)):.4e}  (2500 eps^2 = {2500*EPSMAX**2:.4e})")
P(f"  P1 Gam_max  : g_1% = {g1(lambda y: K1y(y, Gmax)):.4e}")
P(f"  P2 h_max    : g_1% = {g1(lambda y: K2y_closed(y, hmax)):.4e} ; seuil 36 h^2 = {36*hmax**2:.4e}")
P(f"  P3 v_max    : g_1% = {g1(lambda y: K3y(y, vmax)):.4e} ; seuil 36 v^2 = {36*vmax**2:.4e}")

# ---------------- P4 : controle -----------------------------------------------
P("\n== P4 : N = 3 xi (1 + eps xi)  et  N = p 3^p xi^p")
for e in [1e-2, 1e-3, 1e-4]:
    Kz = quad(lambda x: 3*(1 + e*x), 0, 1/3, epsabs=0, epsrel=1e-12)[0]
    eg = 2*(1 - Kz); P(f"  eps={e:.0e}: eps_G={eg:.10e}  -eps/3={-e/3:.10e} rel={abs(eg/(-e/3)-1):.2e}")
def omK(y, p):
    # 1-K(y) = c y^p Int_0^{1/(3y)} t^{p-1} (1 - t/sqrt(1+t^2)) dt, c = p 3^p (sans annulation)
    c = p*3**p
    f = lambda s: np.exp(p*s)*(1 - 1/np.sqrt(1 + np.exp(-2*s)))   # t = e^s, dt = t ds
    smax = np.log(1/(3*y))
    I = quad(f, -60, min(0.0, smax), epsabs=0, epsrel=1e-11, limit=400)[0]
    if smax > 0: I += quad(f, 0, smax, epsabs=0, epsrel=1e-11, limit=400)[0]
    return c*y**p*I
def Ip_closed(p):
    return Gf(1 - p/2)*Gf((1 + p)/2)/(p*np.sqrt(np.pi))
P(f"  controle p=1 : 1-K(1e-3) = {omK(1e-3,1.0):.12f} vs 1-K0 = {1-K0(1e-3):.12f}")
for p in [0.5, 1.0, 1.5, 2.5]:
    gs = np.logspace(-12, -10, 3); qs = []
    for g in gs:
        yy = brentq(lambda t: 2*B*t*omK(t, p) - g, 1e-14, 0.3, xtol=1e-20, rtol=1e-13)
        qs.append(B*yy*(1 - omK(yy, p)))
    sl = np.polyfit(np.log(gs), np.log(qs), 1)[0]
    msg = f"  p={p}: pente dlnq/dlng (g in 1e-12..1e-10) = {sl:.5f}  1/(p+1) = {1/(p+1):.5f}"
    if p < 2:
        y = 1e-9; Ipn = omK(y, p)/(p*3**p*y**p)
        msg += f" ; I_p num(y=1e-9)={Ipn:.6f} ferme Gamma(1-p/2)Gamma((1+p)/2)/(p sqrt(pi))={Ip_closed(p):.6f}"
    else:
        msg += " ; (p>2 : 1-K ~ y^2, pente attendue 1/3)"
    P(msg)

open(OUT, "w").write("\n".join(L) + "\n")
