# v1274_q12_verif.py -- V, dossier 1274
# Q1-Q2 : equilibre et reponse lineaire des pseudo-spins d'Anderson.
# Forme fermee : chi(w)^-1 = h/y0 + (4 y0^2 - w^2) J(w),
#   J(w) = int_0^{1/3} N(xi) dxi / [E (4E^2 - w^2)] = 3 int_{y0}^{E1} dE/(4E^2-w^2)
#        = 3/(4w) ln[(2E1-w)(2y0+w)/((2E1+w)(2y0-w))]   (w hors du continuum)
# Verification : integration directe des equations NON lineaires
#   ds_i/dt = 2 b_i x s_i , b_i = (y,0,xi_i), y = h(t) + 2 sum_i w_i s_i^x
#   (convention du protocole : s aligne sur b), h(t) = h0 + eps*ramp(t)*cos(w t).
import numpy as np
from scipy.integrate import solve_ivp
_trap = getattr(np, "trapezoid", None) or np.trapz

OUT = "/home/claude/dossiers/1274_inertie_polarisation/V/v1274_q12_verif_out.txt"
lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

def K(y): return np.sqrt(1+9*y**2) - 3*y
def E1f(y): return np.sqrt(1/9 + y**2)

def chi_closed(w, y0):
    h0 = y0*(1-K(y0)); E1 = E1f(y0)
    if w == 0:
        J = 0.75*(1/y0 - 1/E1)
    else:
        J = 3/(4*w)*np.log(abs((2*E1-w)*(2*y0+w)/((2*E1+w)*(2*y0-w))))
    return 1.0/(h0/y0 + (4*y0**2 - w**2)*J)

def chi_static_law(y0):
    # dy/dh de la loi h = y(1-K) : 1/(1 - K - y K')
    Kp = 9*y0/np.sqrt(1+9*y0**2) - 3
    return 1.0/(1 - K(y0) - y0*Kp)

def chi_direct_quad(w, y0, n=4000):
    # I(w) = int N 4 xi^2/(E(4E^2-w^2)) ; chi = 1/(1-I) (nu=1)
    E1 = E1f(y0); x, gw = np.polynomial.legendre.leggauss(n)
    E = 0.5*(E1-y0)*x + 0.5*(E1+y0); wt = 0.5*(E1-y0)*gw*3*E   # N dxi = 3 E dE
    xi2 = E**2 - y0**2
    I = np.sum(wt*4*xi2/(E*(4*E**2 - w**2)))
    return 1/(1-I)

P("=== Q1 : equilibre ===")
for y0 in [0.01, 0.05, 0.3, 1.0]:
    n = 200
    E1 = E1f(y0); x, gw = np.polynomial.legendre.leggauss(n)
    E = 0.5*(E1-y0)*x + 0.5*(E1+y0); wt = 0.5*(E1-y0)*gw*3*E
    xi = np.sqrt(E**2-y0**2)
    h0 = y0*(1-K(y0))
    sx = y0/(2*E)                      # s aligne sur b : s = b/(2E)
    yself = h0 + 2*np.sum(wt*sx)
    # energie G(y) : -int N (E - xi) ; formule fermee
    Gq = np.sum(wt*(xi - E)/E * E) if False else np.sum(0.5*(E1-y0)*gw*3*E*(xi-E))
    Gc = y0**3 - ((1+9*y0**2)**1.5 - 1)/27
    P(f"y0={y0}: h0={h0:.6e}  y_autocoh={yself:.12e}  ecart={yself-y0:.1e}  "
      f"K_quad={np.sum(wt/E):.12f} K_ferme={K(y0):.12f}  G_quad={Gq:.10e} G_ferme={Gc:.10e}")

P("\n=== Q2 : limite statique et forme fermee vs quadrature ===")
for y0 in [0.01, 0.05, 0.3, 1.0]:
    P(f"y0={y0}: chi(0) ferme={chi_closed(0,y0):.10f}  loi dy/dh={chi_static_law(y0):.10f}  "
      f"quad={chi_direct_quad(0.0,y0):.10f}")
    for xr in [0.3, 0.7, 0.95]:
        w = 2*y0*xr
        P(f"    w/2y0={xr}: ferme={chi_closed(w,y0):.10f}  quad={chi_direct_quad(w,y0):.10f}")

P("\n=== Q2 : integration directe (non lineaire), petite modulation ===")
def simulate(y0, w, n=300, nper_ramp=8, nper_meas=24, rel=1e-4):
    E1 = E1f(y0); x, gw = np.polynomial.legendre.leggauss(n)
    E = 0.5*(E1-y0)*x + 0.5*(E1+y0); wt = 0.5*(E1-y0)*gw*3*E
    xi = np.sqrt(E**2 - y0**2)
    h0 = y0*(1 - np.sum(wt/E))            # equilibre exact du systeme discret
    chi0 = chi_closed(w, y0)
    eps = rel*y0/abs(chi0)
    T = 2*np.pi/w; Tr = nper_ramp*T; Tend = Tr + nper_meas*T
    def h(t):
        r = np.where(t < Tr, np.sin(0.5*np.pi*t/Tr)**2, 1.0)
        return h0 + eps*r*np.cos(w*t)
    s0 = np.stack([y0/(2*E), np.zeros(n), xi/(2*E)], axis=1).ravel()
    def rhs(t, s):
        s = s.reshape(n, 3)
        y = h(t) + 2*np.sum(wt*s[:, 0])
        bx, bz = y, xi
        ds = np.empty_like(s)
        ds[:, 0] = 2*(0*s[:, 2] - bz*s[:, 1])
        ds[:, 1] = 2*(bz*s[:, 0] - bx*s[:, 2])
        ds[:, 2] = 2*(bx*s[:, 1] - 0*s[:, 0])
        return ds.ravel()
    tm = np.linspace(Tr, Tend, 40*nper_meas+1)
    sol = solve_ivp(rhs, (0, Tend), s0, method="DOP853", rtol=1e-12, atol=1e-14,
                    t_eval=tm)
    S = sol.y.reshape(n, 3, -1)
    y = h(tm) + 2*np.einsum("i,it->t", wt, S[:, 0, :])
    dy = y - y0
    # projection sur cos et sin (trapezes sur un nombre entier de periodes)
    c = _trap(dy*np.cos(w*tm), tm)*2/(Tend-Tr)
    s = _trap(dy*np.sin(w*tm), tm)*2/(Tend-Tr)
    return c/eps, s/eps, chi0, sol.nfev

for y0, xs in [(0.05, [0.25, 0.6, 0.9]), (0.3, [0.3, 0.8]), (0.05, [None])]:
    for xr in xs:
        if xr is None:
            w = 1.3*2*E1f(y0); lab = "1.3*2E1 (au-dessus du continuum)"
        else:
            w = 2*y0*xr; lab = f"{xr}*2y0"
        cr, si, chi0, nf = simulate(y0, w)
        P(f"y0={y0} w={w:.5f} ({lab}): chi_sim={cr:.8f} (quad. {si:.1e})  chi_ferme={chi0:.8f}  "
          f"ecart rel={abs(cr-chi0)/abs(chi0):.2e}  nfev={nf}")

open(OUT, "w").write("\n".join(lines) + "\n")
