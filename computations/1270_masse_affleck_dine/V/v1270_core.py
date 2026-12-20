# v1270_core.py -- V, dossier 1270 : noyau de calcul independant (Affleck-Dine, |Psi|^10/M^6)
# Formulation de V :
#   Psi = phi1 + i phi2 (champs reels canoniques), L = 1/2|dPsi|^2 - V
#   V = 1/2 (m^2 - c_H H^2)|Psi|^2 + |Psi|^10/M^6 + (A m/(6M^3)) (Psi^6 + Psi*^6)
#   adimensionnement : tau = m t, u = Psi/R*, R* = (m M^3)^(1/4), h = H/m = 1/(2 tau) (ere radiative)
#   variable comobile rescalee v = u tau^(3/4)  (v = a^(3/2) u a une amplitude constante a la fin)
#   equation : v'' + [1 - (c_H - 3/4) h^2] v + 10|v|^8 v tau^-6 + 2A conj(v)^5 tau^-3 = 0
#   quanta (principal) : N~ = [1/2|v'|^2 + 1/2 W^2|v|^2 + termes NL]/W, W^2 = 1-(c_H-3/4)h^2 (repere v, sans friction)
#   quanta (controle)  : N~ = tau^(3/2) [1/2|u'|^2 + 1/2 w^2|u|^2]/w , w^2 = 1 - c_H h^2 (invariant adiabatique)
#            avec u' tau^(3/4) = v' - 3v/(4tau)
#   charge : Q~ = tau^(3/2) Im(u* u') = Im(v* v')
#   n/s = (M/M_P,red)^(3/2) * (2tau)^(3/2) N~(tau)/tau^(3/2) / C_g ,  C_g = (2pi^2/45) g_s (90/(pi^2 g))^(3/4)
#        = (M/M_P,red)^(3/2) * 2^(3/2) N~ / C_g
import math, numpy as np
from scipy.integrate import solve_ivp

def v_Cg(g=106.75, gs=None):
    if gs is None: gs = g
    return (2*math.pi**2/45.0)*gs*(90.0/(math.pi**2*g))**0.75

def v_rhs_factory(cH, A):
    def f(t, y):
        v1, v2, p1, p2 = y
        h2 = 0.25/(t*t)
        r2 = v1*v1 + v2*v2
        t3 = 1.0/(t*t*t)
        lin = 1.0 - (cH - 0.75)*h2 + 10.0*r2**4*t3*t3
        z = complex(v1, -v2)**5
        return [p1, p2, -(lin*v1 + 2*A*t3*z.real), -(lin*v2 + 2*A*t3*z.imag)]
    return f

def v_init(cH, A, th0, hi, mode="attracteur"):
    """Conditions initiales a h = hi. mode 'attracteur' : solution de suivi R ~ tau^-1/4 avec
    10X^2 + 2A cos6th X + (1 - (cH+1/4)h^2) = 0, X = R^4 ; mode 'protocole' : R^8 = cH h^2/10, R'=0."""
    tau = 0.5/hi
    if mode == "attracteur":
        c = math.cos(6*th0)
        disc = 4*A*A*c*c - 40*(1 - (cH + 0.25)*hi*hi)
        X = (-2*A*c + math.sqrt(disc))/20.0
        R = X**0.25
        Rp = -R/(4*tau)
    else:
        R = (cH*hi*hi/10.0)**0.125
        Rp = 0.0
    u = R*complex(math.cos(th0), math.sin(th0))
    up = Rp*complex(math.cos(th0), math.sin(th0))
    s = tau**0.75
    v = u*s
    vp = up*s + 0.75*u*tau**(-0.25)
    return tau, [v.real, v.imag, vp.real, vp.imag]

def v_obs(t, y, cH, A):
    v = complex(y[0], y[1]); vp = complex(y[2], y[3])
    w = vp - 0.75*v/t
    h2 = 0.25/(t*t)
    om2 = 1.0 - cH*h2
    om = math.sqrt(om2) if om2 > 0 else float('nan')
    N = (0.5*abs(w)**2 + 0.5*om2*abs(v)**2)/om
    Q = (v.conjugate()*vp).imag
    r2 = abs(v)**2
    rho = 0.5*abs(w)**2 + 0.5*om2*r2 + r2**5/t**6 + (A/3.0)*(v**6).real/t**3   # rho a^3 (unites tau^3/2)
    Om2 = 1.0 - (cH - 0.75)*h2
    Nv = (0.5*abs(vp)**2 + 0.5*Om2*r2 + r2**5/t**6 + (A/3.0)*(v**6).real/t**3)/math.sqrt(Om2)  # invariant adiabatique repere v
    return N, Q, rho, Nv

def v_run(cH, A, th0, hi=100.0, tend=300.0, method="LSODA", rtol=1e-10, atol=1e-13, mode="attracteur",
          g=106.75, ncheck=(0.5,)):
    t0, y0 = v_init(cH, A, th0, hi, mode)
    f = v_rhs_factory(cH, A)
    tev = sorted(set([tend*x for x in ncheck] + [tend]))
    sol = solve_ivp(f, (t0, tend), y0, method=method, rtol=rtol, atol=atol, t_eval=tev, dense_output=False)
    if not sol.success:
        raise RuntimeError(sol.message)
    out = {}
    res = []
    for k, t in enumerate(sol.t):
        N, Q, rho, Nv = v_obs(t, sol.y[:, k], cH, A)
        res.append((t, Nv, Q, rho, N))
    t, N, Q, rho, Nu = res[-1]
    Cg = v_Cg(g)
    out["K"] = 2**1.5*N/Cg               # n/s a M = M_P,red
    out["eps"] = abs(Q)/N
    out["Qsigned"] = Q/N
    out["N"] = N; out["Q"] = Q
    out["drift_N"] = abs(res[-1][1]/res[0][1] - 1)       # derive de N a^3 entre tend/2 et tend
    out["drift_rho"] = abs(res[-1][3]/res[0][3] - 1)     # derive de rho a^3 entre tend/2 et tend
    out["nfev"] = sol.nfev
    out["K_urepere"] = 2**1.5*Nu/Cg      # meme chose avec l'invariant du repere u (oscillations O(h))
    out["drift_Nu"] = abs(res[-1][4]/res[0][4] - 1)
    return out

# --- constantes cosmologiques (PDG 2024) ---
v_rho_crit_h2_GeVcm3 = 1.05368e-5      # rho_crit/h^2 en GeV cm^-3 (PDG : 1.053 672(24)e-5)
v_Omch2 = 0.120
v_T0_K = 2.7255
v_kB_eV = 8.617333262e-5
v_hbarc_eVcm = 1.973269804e-5
def v_s0_cm3(gs0=3.909):
    T = v_kB_eV*v_T0_K/v_hbarc_eVcm      # cm^-1
    return (2*math.pi**2/45.0)*gs0*T**3
def v_rhoc_over_s_eV(gs0=3.909):
    rho = v_Omch2*v_rho_crit_h2_GeVcm3*1e9   # eV cm^-3
    return rho/v_s0_cm3(gs0)
