# E 1274 — dynamique des pseudo-spins des couches (Anderson) : réponse, seuil, inertie
# Unités : énergie des couches E_c, temps hbar/E_c. Spins classiques |S| = 1/2, H = sum 2 b.S, dS/dt = 2 b x S,
# fondamental S = -(1/2) b/|b|, b = (y, 0, xi). Autocohérence : y = s - 2 int N S_x dxi  (=> y = s + y K(y) à l'équilibre)
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
XM = 1/3
out = []
def P(s):
    out.append(s); print(s, flush=True)
def K_law(y): return np.sqrt(1+9*y*y) - 3*y
def Pi(om, y0):
    f = lambda x: 3*x*4*x*x/(np.sqrt(x*x+y0*y0)*(4*(x*x+y0*y0) - om*om))
    v, _ = quad(f, 0, XM, epsabs=1e-15, epsrel=1e-12, limit=400); return v
def s_of_y(y): return y*(1-K_law(y))
P("Q2 limite statique : 1 - Pi(0) = ds/dy (loi)")
for y0 in [1e-3, 1e-2, 0.05, 0.2]:
    h = 1e-7*max(y0,1e-3)
    dsdy = (s_of_y(y0+h) - s_of_y(y0-h))/(2*h)
    P(f"   y0={y0}: 1-Pi(0)={1-Pi(0,y0):.12f} ds/dy={dsdy:.12f} ; 6 y0={6*y0:.6f}")
P("Q3 seuil omega = 2 y0 : 1 - Pi(2y0^-) ; prédiction petit y0 : 3 y0 (aucun pôle sous le seuil)")
for y0 in [1e-4, 1e-3, 1e-2, 0.05]:
    v = 1 - Pi(2*y0*(1-1e-9), y0)
    xs = np.linspace(0, 0.999999, 400)
    mn = min(1 - Pi(2*y0*x, y0) for x in xs)
    P(f"   y0={y0}: 1-Pi(seuil)={v:.6e} (3y0={3*y0:.3e}, rapport {v/(3*y0):.4f}) ; min sur [0,seuil) = {mn:.6e} > 0")
P("Q4 Omega : 1 - Pi(om) ≈ (1-Pi(0)) (1 - om^2/Omega^2) ; prédiction petit y0 : Omega = 2 sqrt(3) y0")
for y0 in [1e-4, 1e-3, 1e-2, 0.05]:
    om = 1e-3*y0
    a0_ = 1 - Pi(0, y0); a1 = 1 - Pi(om, y0)
    Om = om/np.sqrt((a0_ - a1)/a0_)
    # forme fermée de la dérivée : dPi/d(om^2) à 0 = int N 4 xi^2/(E (4E^2)^2)
    d, _ = quad(lambda x: 3*x*4*x*x/(np.sqrt(x*x+y0*y0)*16*(x*x+y0*y0)**2), 0, XM, epsabs=1e-15, epsrel=1e-12, limit=400)
    Om2 = np.sqrt(a0_/d)
    P(f"   y0={y0}: Omega(diff fin)={Om:.8e} Omega(forme fermée)={Om2:.8e} ; Omega/(2 sqrt3 y0)={Om2/(2*np.sqrt(3)*y0):.6f}")

# Q2 contrôle temporel : intégration directe, petite modulation de s
def simulate(y0, om, eps=1e-6, n=3000, T=None):
    # grille en xi (milieux), poids N dxi
    xi = (np.arange(n)+0.5)/n*XM; w = 3*xi*(XM/n)
    s0 = s_of_y(y0)
    E = np.sqrt(xi*xi + y0*y0)
    S0 = np.concatenate([-0.5*y0/E, np.zeros(n), -0.5*xi/E])
    if T is None: T = 60*2*np.pi/om
    tr = 8*2*np.pi/om
    def s_t(t): return s0 + eps*np.sin(om*t)*0.5*(1+np.tanh((t-tr)/(tr/4)))
    def rhs(t, Y):
        Sx, Sy, Sz = Y[:n], Y[n:2*n], Y[2*n:]
        y = s_t(t) - 2*np.dot(w, Sx)
        bx, bz = y, xi
        # 2 b x S, b = (bx, 0, bz)
        return np.concatenate([2*(0*Sz - bz*Sy), 2*(bz*Sx - bx*Sz), 2*(bx*Sy - 0*Sx)])
    ts = np.linspace(T*0.5, T, 4000)
    sol = solve_ivp(rhs, (0, T), S0, t_eval=ts, rtol=1e-10, atol=1e-13, method="DOP853")
    Sx = sol.y[:n]
    y = np.array([s_t(t) for t in ts]) - 2*(w @ Sx)
    dy = y - y.mean()
    # amplitude en phase/quadrature
    c = 2*np.mean(dy*np.sin(om*ts)); q = 2*np.mean(dy*np.cos(om*ts))
    return np.hypot(c, q)/eps
P("Q2 contrôle par intégration directe (y0 = 0,05 ; n = 3000 couches)")
y0 = 0.05
for om in [0.02, 0.05, 0.08]:
    chi_th = 1/(1 - Pi(om, y0))
    chi_n = simulate(y0, om)
    P(f"   om={om}: chi forme fermée={chi_th:.6f} intégration={chi_n:.6f} rel={chi_n/chi_th-1:+.2e}")
# Q5 échelles
hbar = 6.582119569e-16  # eV s
P("Q5 échelles (E_c = 3 eV) : tau = 1/Omega = sqrt(3) (hbar/E_c) sqrt(a0/g_b) au premier ordre")
for gb in [1e-4, 1e-2, 1, 10]:
    y = brentq(lambda y: 12*y*(1-K_law(y)) - gb, 1e-9, 20.0)
    d, _ = quad(lambda x: 3*x*4*x*x/(np.sqrt(x*x+y*y)*16*(x*x+y*y)**2), 0, XM, epsabs=1e-15, epsrel=1e-12, limit=400)
    Om = np.sqrt((1-Pi(0,y))/d)
    P(f"   g_b/a0={gb}: y0={y:.4e} Omega={Om:.4e} E_c/hbar ; tau={hbar/3/Om:.3e} s")
# vitesse de propagation si la cohésion kappa |grad q|^2 est équilibrée par cette inertie
kap = 0.1*(3.0857e19)**2  # m^2
c = 2.998e8
for gb in [1e-4, 1]:
    y = brentq(lambda y: 12*y*(1-K_law(y)) - gb, 1e-9, 20.0)
    # densités : cinétique (2B^2/4piG) (1/2) m_y ydot^2, m_y = (1-Pi0)/Omega^2 (en (hbar/E_c)^2) ; gradient (kappa/2)(1/4piG) |grad q|^2, dq/dy = B (yK)'
    d, _ = quad(lambda x: 3*x*4*x*x/(np.sqrt(x*x+y*y)*16*(x*x+y*y)**2), 0, XM, epsabs=1e-15, epsrel=1e-12, limit=400)
    m_y = d                     # (1-Pi0)/Omega^2 = d
    dqdy = 6*( (y+1e-9)*K_law(y+1e-9) - (y-1e-9)*K_law(y-1e-9) )/2e-9   # en a0 = B/6 : q/a0 = 6 y K ; on travaille en unités de B : q/B = yK
    dqdy_B = dqdy/6
    v2 = kap*dqdy_B**2/(2*m_y) * (3/hbar)**2   # m^2/s^2
    P(f"   g_b/a0={gb}: vitesse de propagation avec la seule inertie des pseudo-spins = {np.sqrt(v2):.3e} m/s = {np.sqrt(v2)/c:.2e} c")
txt = "\n".join(out)
open("/home/claude/dossiers/1274_inertie_polarisation/E/e1274_out.txt", "w").write(txt + "\n")
