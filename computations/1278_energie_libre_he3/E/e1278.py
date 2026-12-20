# E 1278 — l'équation d'état de la GKR dérivée de l'énergie libre BCS de l'hélium 3
# Unités : N_F = 1. Contrôles par quadrature des formes fermées ; SPARC pour Q5.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
OUT = "/home/claude/dossiers/1278_energie_libre_he3/E/e1278_out.txt"
out = []
def P(s=""):
    out.append(str(s)); print(s, flush=True)
gam = 0.5772156649015329

# ---------------- Q1 : spectre, densité d'états polaire, Delta_P(0)/T_c -------------
P("Q1 — spectre PdB et densité polaire")
rng = np.random.default_rng(1)
for _ in range(3):
    Dpar, Dperp = rng.uniform(0.5, 2), rng.uniform(0, 0.5); k = rng.normal(size=3); k /= np.linalg.norm(k)
    d = np.array([Dperp*k[0], Dperp*k[1], Dpar*k[2]])
    lhs = d @ d; rhs = (Dpar**2 - Dperp**2)*k[2]**2 + Dperp**2
    P(f"   |d|² = {lhs:.15f}, De² mu² + y² = {rhs:.15f}")
def Npol(E):   # Delta_e = 1
    return np.pi*E/2 if E <= 1 else E*np.arcsin(1/E)
def Npol_q(E):
    m = min(E, 1.0)
    return quad(lambda mu: E/np.sqrt(E*E - mu*mu), 0, m, limit=200)[0]
for E in [0.3, 0.9, 2.5]:
    P(f"   N_pol({E}) forme fermée {Npol(E):.12f}  quadrature {Npol_q(E):.12f}")
# Delta_P(0)/T_c : 1/lambda = 3<mu^2 asinh(w/(D mu))> ; 1/lambda = int_0^w tanh(e/2T)/e
w = 1e4
lam_inv = lambda D: 3*quad(lambda mu: mu*mu*np.arcsinh(w/(D*mu)), 0, 1, limit=200)[0]
Tc_inv = lambda T: quad(lambda e: np.tanh(e/(2*T))/e, 0, w, limit=500, points=[T, 10*T])[0]
for D in [1.0, 3.0, 10.0]:
    li = lam_inv(D); T = brentq(lambda T: Tc_inv(T) - li, 1e-3, 100)
    P(f"   Delta_P = {D}: Delta_P/T_c = {D/T:.6f} (forme fermée (pi/e^gamma) e^(1/3) = {np.pi/np.exp(gam)*np.exp(1/3):.6f})")

# ---------------- Q2 : criticité et relaxation (couplage faible, omega_c -> inf) ----
P("\nQ2 — criticité ; énergie réduite Omega(D, y) = -D²/18 + y²/2 + <a ln a>/2, a = D² mu² + y² (Delta_P = 1)")
def ala(D, y):      # <a ln a>, mu in [0,1], forme fermée
    A = D*D + y*y
    if y == 0: return (2/3)*D*D*np.log(D) - (2/9)*D*D
    I0 = np.log(A) - 2 + 2*(y/D)*np.arctan(D/y)                    # <ln a>
    c = y/D
    I2 = np.log(A)/3 - 2/9 + (2/3)*c*c - (2/3)*c**3*np.arctan(1/c)   # <mu² ln a>
    return D*D*I2 + y*y*I0
for D, y in [(1, 0.1), (1.3, 0.7), (0.8, 2.0)]:
    q = quad(lambda mu: (D*D*mu*mu + y*y)*np.log(D*D*mu*mu + y*y), 0, 1, limit=200)[0]
    P(f"   <a ln a>(D={D}, y={y}) forme fermée {ala(D, y):.14f}  quadrature {q:.14f}")
# coefficient de y² : pair (1/3)(1/lam_par) + (2/3)(1/lam_perp) - <ln(2w/(D mu))> ; criticité 1/lam_perp = 1/lam_par + 1
L0 = np.log(2*w); lpar = 3*quad(lambda mu: mu*mu*np.arcsinh(w/mu), 0, 1, limit=200)[0]
kin = quad(lambda mu: np.arcsinh(w/mu), 0, 1, limit=200)[0]
lperp_c = (kin - lpar/3)*1.5
P(f"   omega_c = 1e4 Delta_P : 1/lam_perp,c - 1/lam_par = {lperp_c - lpar:.8f}  (prédit 1, à O(Delta²/omega²)) ; T_c,perp/T_c,par = e^-1 = {np.exp(-1):.6f}")
# même coefficient à Delta_par fixé : -<(1-mu²) asinh(w/mu)> + (2/3)/lam_perp
kin2 = quad(lambda mu: (1 - mu*mu)*np.arcsinh(w/mu), 0, 1, limit=200)[0]
P(f"   à Delta_par fixé : alpha = (2/3)/lam_perp,c - <(1-mu²)asinh> = {(2/3)*lperp_c - kin2:.2e} (nul)")
Om = lambda D, y: -D*D/18 + y*y/2 + 0.5*ala(D, y)
P("   Omega(1,y) - Omega(1,0) contre (pi/3) y³ - y⁴/4 ; relaxé contre (pi/3) y³ - y⁴ :")
for y in [1e-3, 3e-3, 1e-2, 3e-2]:
    f0 = Om(1, y) - Om(1, 0)
    r = minimize_scalar(lambda D: Om(D, y), bounds=(0.5, 1.5), method="bounded", options={"xatol": 1e-13})
    fr = r.fun - Om(1, 0)
    P(f"   y={y:.0e}: fixé ({f0 - np.pi/3*y**3:+.5e})/y⁴ = {(f0 - np.pi/3*y**3)/y**4:+.5f} ; relaxé ({fr - np.pi/3*y**3:+.5e})/y⁴ = {(fr - np.pi/3*y**3)/y**4:+.5f} ; D*² - 1 = {r.x**2 - 1:+.4e} (prédit -3y² = {-3*y*y:+.4e})")

# ---------------- Q3 : famille W (coupure en énergie de quasi-particule) -----------
P("\nQ3 — famille W : densité polaire coupée à W Delta_e, critique, rho(0) = 3")
Zt = lambda W: W*np.arcsin(1/W) + np.arccosh(W)                          # int rho dE / N_F, Delta_e = 1
I1 = lambda W: (W*W/2)*np.arcsin(1/W) + 0.5*np.sqrt(W*W - 1) - np.pi/4   # int_1^W x arcsin(1/x)
asat = lambda W: (np.pi/Zt(W)**2)*(np.pi/4 + I1(W))
Cpl = lambda W: 0.5 + Zt(W)*(np.arcsin(1/W)/W + np.sqrt(1 - 1/W**2))/(2*np.pi**2)
for W in [1.5, 3, 20]:
    zq = quad(lambda E: Npol(E)/E, 0, W, points=[1], limit=200)[0]
    iq = quad(lambda x: x*np.arcsin(1/x), 1, W, limit=200)[0]
    pfq = -np.pi/2 + quad(lambda x: np.arcsin(1/x)/x**2, 1, W, limit=200)[0]   # pf int rho/E² (Delta=1)
    Cq = 0.5 - (pfq/zq)/(8*((np.pi/2)/zq)**2)
    P(f"   W={W}: Z {Zt(W):.12f}/{zq:.12f} ; I1 {I1(W):.12f}/{iq:.12f} ; C {Cpl(W):.12f}/{Cq:.12f}")
P(f"   W = 1 : a_sat/a_prof = {asat(1.0):.15f} ; C = {Cpl(1.0):.15f} (5/8 = 0.625)")
for W in [1.0, 1.1, 1.3, 1.5, 2, 3, 5, 10, 100, 1e4]:
    fr_tail = I1(W)/(np.pi/4 + I1(W))
    P(f"   W={W:8g}: Z = {Zt(W):.5f} ; a_sat/a_prof = {asat(W):.5f} ; C = {Cpl(W):.5f} ; part des états (pondérés par N) au-delà de Delta_e = {fr_tail:.4f}")

# noyau de la loi, unités GKR (Delta = pi/(6 Z)), contrôle W = 1 -> sqrt(1+9y²)-3y
def K_W(y, W):
    Z = Zt(W); D = np.pi/(6*Z)
    inner = 3*(np.sqrt(D*D + y*y) - y)
    if W == 1: return inner
    tail = quad(lambda x: np.arcsin(1/x)*x/np.sqrt(x*x + (y/D)**2), 1, W, limit=400, epsrel=1e-13)[0]/Z
    return inner + tail
for y in [0.01, 0.3, 3.0]:
    P(f"   K_1({y}) = {K_W(y, 1.0):.15f} contre GKR {np.sqrt(1+9*y*y) - 3*y:.15f}")
for W in [2.0, 10.0]:
    P(f"   W={W}: K(0) = {K_W(1e-12, W):.12f} (critique : 1)")

# ---------------- Q4 : couplage faible standard, coupure en epsilon ----------------
P("\nQ4 — couplage faible, coupure omega_c : K_L(t) = [L + 1 - ln(1+t²)/2 - t arctan(1/t)]/(L+1), t = y/Delta_e")
def K_L(t, L): return (L + 1 - 0.5*np.log1p(t*t) - t*np.arctan(1/t))/(L + 1)
for L, t in [(4.0, 0.2), (4.0, 3.0), (8.0, 1.0)]:
    wc = np.exp(L)/2   # Delta_e = 1
    q = quad(lambda mu: np.arcsinh(wc/np.sqrt(mu*mu + t*t)), 0, 1, limit=200)[0]
    q0 = quad(lambda mu: np.arcsinh(wc/mu), 0, 1, limit=200)[0]
    P(f"   L={L}, t={t}: forme fermée {K_L(t, L):.10f} ; quadrature (omega fini) {q/q0:.10f}")
P("   régimes (unités GKR, Delta = pi/(6(L+1)), B = 6 a0) : g/g_b et q/a0")
for L in [2.0, 4.0, 6.0]:
    D = np.pi/(6*(L + 1))
    for t in [0.01, 1, 10, 100]:
        if t > 0.3*np.exp(L): continue
        y = t*D; K = K_L(t, L); gb = 12*y*(1 - K); qq = 6*y*K
        P(f"   L={L}: t={t:6g}  g_b/a0 = {gb:.3e}  q/a0 = {qq:.3e}  g/g_b = {1 + qq/gb:.3f}  (racine de Milgrom : {1 + np.sqrt(1/gb):.3f})")

open(OUT, "w").write("\n".join(out) + "\n")
