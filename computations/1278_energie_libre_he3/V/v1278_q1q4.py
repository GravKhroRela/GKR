# V 1278 -- controles numeriques des formes fermees Q1-Q4
import numpy as np
from scipy import integrate, optimize
OUT = '/home/claude/dossiers/1278_energie_libre_he3/V/v1278_q1q4.txt'
lines = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); lines.append(s)
quad = lambda f, a, b, **k: integrate.quad(f, a, b, epsabs=0, epsrel=1e-13, limit=400, **k)[0]
def rel(a, b): return abs(a-b)/max(abs(b), 1e-300)

# ---------------- Q1 ----------------
P('=== Q1 ===')
# spectre : |d|^2 = Dpar^2 mu^2 + Dperp^2 (1-mu^2) = y^2 + De^2 mu^2
rng = np.random.default_rng(1)
err = 0
for _ in range(1000):
    Dp, Dq = rng.uniform(0.1, 2, 2); k = rng.normal(size=3); k /= np.linalg.norm(k)
    d = np.array([Dq*k[0], Dq*k[1], Dp*k[2]])
    err = max(err, abs(d@d - (Dq**2 + (Dp**2 - Dq**2)*k[2]**2)))
P('spectre |d|^2 = y^2 + De^2 mu^2 : max err (1000 tirages) =', err)
# DOS polaire (par spin, normalisee a 1 dans l'etat normal, eps>0)
def Npol_closed(E, D=1.0):
    x = E/D
    return np.pi*x/2 if x <= 1 else x*np.arcsin(1/x)
def Npol_quad(E, D=1.0):
    # N(E) = <E/sqrt(E^2 - D^2 mu^2)>_{mu in [0,1], D mu<E}
    m = min(1.0, E/D)
    # substitution mu = (E/D) sin t
    if E/D <= 1: return quad(lambda t: (E/D), 0, np.pi/2)
    return quad(lambda t: E/D*1.0, 0, np.arcsin(D/E))
for E in [0.3, 0.9, 1.7, 5.0]:
    # quadrature directe en mu
    m = min(1.0, E)
    q = quad(lambda mu: E/np.sqrt(E**2 - mu**2), 0, m)
    P(f'N_pol(E={E}) forme fermee={Npol_closed(E):.15f} quad={q:.15f} rel={rel(Npol_closed(E), q):.2e}')
for E in [10, 100, 1000]:
    P(f'queue E={E}: N-1 = {Npol_closed(E)-1:.6e}, 1/(6x^2)+3/(40x^4) = {1/(6*E**2)+3/(40*E**4):.6e}')
# Delta_P(0)/Tc : 1/lam = <3mu^2 arcsinh(w/(D mu))> = ln(2 e^g w/(pi Tc)) (Tc formule de BCS, w>>Tc)
g = np.euler_gamma
closed = np.pi*np.exp(1/3 - g)
for w in [1e3, 1e5, 1e7]:
    # avec Tc=1, 1/lam = ln(2 e^g w/pi) (Tc << w); resoudre gap eq pour D
    lam_inv = np.log(2*np.exp(g)*w/np.pi)
    f = lambda D: quad(lambda mu: 3*mu**2*np.arcsinh(w/(D*mu)), 0, 1) - lam_inv
    D = optimize.brentq(f, 0.5, 5, xtol=1e-15, rtol=1e-15)
    P(f'w/Tc={w:.0e}: Delta_P(0)/kTc = {D:.12f}  (forme fermee pi e^(1/3-gamma) = {closed:.12f}, rel={rel(D,closed):.1e})')

# ---------------- Q2 ----------------
P('=== Q2 ===')
# Omega/N_F = Dpar^2/(3 lpar) + 2 Dperp^2/(3 lperp) - 2 int_0^w deps <sqrt(eps^2+|d|^2) - eps>
def Fdiff(a, w):
    # int_0^w (sqrt(e^2+a) - e) de, forme stable
    if a <= 0: return 0.0
    return w*a/(np.sqrt(w*w+a)+w)/2 + a/2*np.arcsinh(w/np.sqrt(a))
def Om(Dpar2, y2, lpar_inv, lperp_inv, w):
    # Omega/N_F - (etat normal) ; Dperp^2 = y2
    return Dpar2*lpar_inv/3 + 2*y2*lperp_inv/3 - 2*quad(lambda mu: Fdiff(Dpar2*mu**2 + y2*(1-mu**2), w), 0, 1, points=[1e-6,1e-3])
w = 1e4; De = 1.0; L = np.log(2*w/De)
# polar gap eq exact for De=1 at given w
lpar_inv = quad(lambda mu: 3*mu**2*np.arcsinh(w/mu), 0, 1)
P(f'1/lam_par (exact) = {lpar_inv:.12f} ; L+1/3 = {L+1/3:.12f}')
# critical lperp: coefficient y^2 at fixed De : d/dy2 [ (De^2+y2)/(3lp) + 2y2/(3lq) - 2int <E>] = 1/(3lp)+2/(3lq) - <asinh(w/(De mu))>
A_fixDe = quad(lambda mu: np.arcsinh(w/mu), 0, 1)
lperp_crit = (A_fixDe - lpar_inv/3)*3/2
P(f'1/lam_perp critique (exact) = {lperp_crit:.12f} ; 1/lam_par + 1 = {lpar_inv+1:.12f} ; diff-1 = {lperp_crit-lpar_inv-1:.2e} (O(De^2/w^2))')
P(f'T_c_perp/T_c_par = exp(-(1/lq-1/lp)) = {np.exp(-(lperp_crit-lpar_inv)):.12f} ; 1/e = {np.exp(-1):.12f}')
# fixed Dpar: coefficient = 2/(3lq) - <(1-mu^2) asinh(w/(Dpar mu))>
A_fixDpar = quad(lambda mu: (1-mu**2)*np.arcsinh(w/mu), 0, 1)
lperp_crit2 = A_fixDpar*3/2
P(f'1/lam_perp critique (Dpar fixe) = {lperp_crit2:.12f} ; rel diff avec De fixe = {rel(lperp_crit2, lperp_crit):.1e}')
# numerical second derivative check of Omega in y2 at fixed De, with lperp critical -> coefficient zero
for h in [1e-4, 1e-5]:
    c = (Om(De**2+h, h, lpar_inv, lperp_crit, w) - Om(De**2, 0, lpar_inv, lperp_crit, w))/h
    c2 = (Om(De**2, h, lpar_inv, lperp_crit, w) - Om(De**2, 0, lpar_inv, lperp_crit, w))/h
    P(f'h={h}: dOmega/dy2 (De fixe) = {c:.3e} ; (Dpar fixe) = {c2:.3e}   [attendu 0 + O(y)]')
# y^3 coefficient at fixed De : Omega - Omega0 = (pi/(3 De)) y^3 + ...
P('Omega(De fixe, y) - Omega(0), lambda_perp critique :')
for y in [1e-4, 3e-4, 1e-3, 3e-3, 1e-2]:
    dO = Om(De**2+y*y, y*y, lpar_inv, lperp_crit, w) - Om(De**2, 0, lpar_inv, lperp_crit, w)
    P(f'  y={y}: dOmega/y^3 = {dO/y**3:.10f} ; pi/3 = {np.pi/3:.10f}')
# relaxation of De at fixed y : energy shift ~ -(3/4) y^4/De^2
P('relaxation de De a y fixe : (Omega_min_De - Omega_De=1)/y^4, attendu -3/4 :')
for y in [1e-3, 3e-3, 1e-2, 3e-2]:
    f = lambda D: Om(D*D+y*y, y*y, lpar_inv, lperp_crit, w)
    r = optimize.minimize_scalar(f, bounds=(1-20*y*y, 1+5*y*y), method='bounded', options={'xatol':1e-14})
    P(f'  y={y}: dDe/y^2 = {(r.x-1)/y**2:.5f} (attendu -3/2) ; dOmega/y^4 = {(r.fun - f(1.0))/y**4:.5f}')

# ---------------- Q3 ----------------
P('=== Q3 ===')
def S(W): return W*np.arcsin(1/W) + np.arccosh(W)
def ratio(W): return np.pi*(W**2*np.arcsin(1/W) + np.sqrt(W*W-1))/(2*S(W)**2)
def J(W): return np.pi/2 - np.arcsin(1/W)/W - np.sqrt(1-1/W**2)
def Cc(W): return 0.5 + S(W)/(4*np.pi)*(1 - 2*J(W)/np.pi)
def params(W):
    c = 1/S(W); D = np.pi/(6*S(W)); return c, D
def rho(x, W):
    c, D = params(W)
    if x <= D: return c*np.pi/(2*D)
    if x <= W*D: return c*np.arcsin(D/x)/D
    return 0.0
P(f'W=1 : S={S(1.0)!r} (pi/2={np.pi/2!r}), Delta_e={params(1.0)[1]!r}, a_sat/a_prof={ratio(1.0)!r}, C={Cc(1.0)!r}')
P(f'  |a_sat/a_prof-1| = {abs(ratio(1.0)-1):.1e} ; |C-5/8| = {abs(Cc(1.0)-5/8):.1e}')
for W in [1.0, 1.5, 3.0, 20.0]:
    c, D = params(W)
    norm = quad(lambda x: rho(x, W), 0, D) + quad(lambda x: rho(x, W), D, W*D)
    r0 = rho(0, W)
    mDelta = quad(lambda x: x*rho(x, W), 0, D) + quad(lambda x: x*rho(x, W), D, W*D)
    rq = 2*r0*mDelta
    # partie finie : pf int_0^b rho/x^2 = int_0^b (rho - r0)/x^2 - r0/b
    b = W*D
    pf = quad(lambda x: (rho(x, W)-r0)/x**2, D, b) - r0/b if W > 1 else -r0/b
    Cq = 0.5 - pf/(8*r0**2)
    P(f'W={W}: norm={norm:.15f} rho(0)={r0:.15f} | ratio ferme={ratio(W):.14f} quad={rq:.14f} rel={rel(ratio(W),rq):.1e} | C ferme={Cc(W):.14f} quad={Cq:.14f} rel={rel(Cc(W),Cq):.1e}')
for W in [10, 100, 1e3, 1e4]:
    P(f'W={W:g}: S={S(W):.6f} (1+ln2W={1+np.log(2*W):.6f}), ratio={ratio(W):.6g} (pi W/(1+ln2W)^2={np.pi*W/(1+np.log(2*W))**2:.6g}), C={Cc(W):.6f} (asympt 1/2+(1+ln2W)/(2pi^2) = {0.5+(1+np.log(2*W))/(2*np.pi**2):.6f})')
# K_W(y) closed form vs quadrature
def K_closed(y, W):
    c, D = params(W)
    def I(t):
        # arcsin(z), z = ((y^2-D^2)t - 2y^2D^2)/(t(y^2+D^2)), ecrit sous forme stable : 1+z = 2y^2(t-D^2)/(t(y^2+D^2))
        asz = -np.pi/2 + 2*np.arcsin(y*np.sqrt(max(t-D*D, 0)/(t*(y*y+D*D))))
        return 2*np.log(np.sqrt(t+y*y)+np.sqrt(max(t-D*D, 0))) + (y/D)*asz
    # en t = D^2 l'argument de l'arcsin vaut exactement -1 : I(D^2) = 2 ln sqrt(D^2+y^2) - (y/D) pi/2 (evite la perte de precision sqrt(eps))
    I_low = np.log(D*D+y*y) - (y/D)*np.pi/2
    return (c/D)*(-np.pi*y/2 + np.arcsin(1/W)*np.sqrt(W*W*D*D+y*y) + D/2*(I(W*W*D*D)-I_low))
def K_quad(y, W):
    c, D = params(W)
    # partie lineaire : forme triviale ; queue : substitution x = D/sin(phi) (integrand lisse)
    lin = quad(lambda x: rho(x, W)*x/np.sqrt(x*x+y*y), 0, D)
    if W == 1: return lin
    def g(ph):
        x = D/np.sin(ph)
        return c*ph/D * x/np.sqrt(x*x+y*y) * D*np.cos(ph)/np.sin(ph)**2
    return lin + quad(g, np.arcsin(1/W), np.pi/2)
for W in [1.0, 2.0, 30.0]:
    for y in [1e-3, 0.1, 3.0, 30.0]:
        P(f'K_W closed vs quad: W={W} y={y}: {K_closed(y,W):.15f} {K_quad(y,W):.15f} rel={rel(K_closed(y,W),K_quad(y,W)):.1e}')
P(f'W=1 K vs sqrt(1+9y^2)-3y : y=0.2 -> {K_closed(0.2,1.0):.15f} {np.sqrt(1+9*0.04)-0.6:.15f}')
# fractions
for W in [1.0, 1.1, 1.5, 2.0, 3.0]:
    c, D = params(W)
    frac_rho = 1 - c*np.pi/2
    frac_N = 1 - (np.pi/4)/((W*W/2)*np.arcsin(1/W) + np.sqrt(W*W-1)/2)
    P(f'W={W}: fraction couches (rho) au-dela De = {frac_rho:.5f} ; fraction etats (N) = {frac_N:.5f} ; L_eq=S-1={S(W)-1:.5f} ; ln(2W)={np.log(2*W):.5f}')

# ---------------- Q4 ----------------
P('=== Q4 ===')
def K_wc_closed(y, De, w):
    eta = y/De; L = np.log(2*w/De)
    return 1 - (0.5*np.log1p(eta**2) + eta*np.arctan(1/eta))/(L+1)
def K_wc_exact(y, De, w):
    num = quad(lambda mu: np.arcsinh(w/np.sqrt(De**2*mu**2+y*y)), 0, 1)
    den = quad(lambda mu: np.arcsinh(w/(De*mu)), 0, 1)
    return num/den
for w in [1e4, 1e8]:
    for y in [1e-3, 0.5, 20.0]:
        a, b = K_wc_closed(y, 1.0, w), K_wc_exact(y, 1.0, w)
        P(f'w/De={w:.0e} y/De={y}: K ferme={a:.15f} exact(asinh)={b:.15f} rel={rel(a,b):.1e}')
# regimes, B=1 : g_b = 2 y (1-K), q = y K
w = 1e6; L = np.log(2*w)
for y in [1e-4, 1e-3]:
    K = K_wc_exact(y, 1.0, w); gb = 2*y*(1-K); q = y*K
    P(f'y={y:g}<<De : q^2/g_b = {q*q/gb:.6f} ; (L+1)/pi = {(L+1)/np.pi:.6f}')
for y in [1e2, 1e3, 1e4]:
    K = K_wc_exact(y, 1.0, w)
    P(f'De<<y={y:g}<<w : K = {K:.6f} ; ln(2w/y)/(L+1) = {np.log(2*w/y)/(L+1):.6f}')
for y in [1e8, 1e10]:
    K = K_wc_exact(y, 1.0, w)
    P(f'y={y:g}>>w : q = yK = {y*K:.6f} ; w/(L+1) = {w/(L+1):.6f}  (a_sat/a_prof = pi w/(De(L+1)^2) = {np.pi*w/(L+1)**2:.4g})')
open(OUT, 'w').write('\n'.join(lines)+'\n')
