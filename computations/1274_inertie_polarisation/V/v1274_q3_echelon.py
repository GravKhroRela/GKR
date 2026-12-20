# v1274_q3_echelon.py -- V, dossier 1274
# Q3 (verification temporelle) : reponse a un petit echelon de h (integration directe
# des pseudo-spins non lineaires, continuum discretise finement) comparee a
#  (a) la prediction lineaire exacte tiree de la forme fermee :
#      R(t) = chi(0) - (2/pi) int_{2y0}^{2E1} Im chi(w) cos(w t)/w dw   (R(0+) = chi(inf) = 1)
#  (b) la contribution du seul pole du second feuillet : chi(0) + 2 Re[Z e^{-i w* t}/w*].
import numpy as np, cmath
from scipy.integrate import solve_ivp

OUT = "/home/claude/dossiers/1274_inertie_polarisation/V/v1274_q3_echelon_out.txt"
lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); lines.append(s)

def K(y): return np.sqrt(1+9*y**2) - 3*y
def E1f(y): return np.sqrt(1/9 + y**2)
y0 = 0.05; E1 = E1f(y0); h0 = y0*(1-K(y0))

def chiinv(w, sheet=1):
    w = complex(w)
    J = 3/(4*w)*(cmath.log(2*E1-w) - cmath.log(2*E1+w) + cmath.log(2*y0+w) - cmath.log(2*y0-w))
    if sheet == 2: J += 3/(4*w)*2j*np.pi
    return h0/y0 + (4*y0**2 - w**2)*J

# pole du second feuillet (Newton complexe)
z = 2*y0*(1.07-0.19j)
for _ in range(100):
    f = chiinv(z, 2); d = (chiinv(z+1e-8, 2)-chiinv(z-1e-8, 2))/2e-8
    z -= f/d
    if abs(f/d) < 1e-15: break
ws = z; Z = 1/((chiinv(ws+1e-8, 2)-chiinv(ws-1e-8, 2))/2e-8)
chi0 = 1/chiinv(1e-12*y0).real
P(f"y0={y0}, h0={h0:.6e}, chi(0)={chi0:.6f}, pole w*={ws.real:.6f}{ws.imag:+.6f}j "
  f"(w*/2y0={ws/(2*y0):.5f}), residu Z={Z:.5f}")

# prediction lineaire exacte
wg = np.linspace(2*y0, 2*E1, 400001)[1:-1]
imchi = np.array([(1/chiinv(complex(w, 1e-14))).imag for w in wg])
def R_exact(t):
    return chi0 - (2/np.pi)*np.trapezoid(imchi*np.cos(wg*t)/wg, wg) if hasattr(np, "trapezoid") \
        else chi0 - (2/np.pi)*np.trapz(imchi*np.cos(wg*t)/wg, wg)
def R_pole(t): return chi0 + 2*(Z*np.exp(-1j*ws*t)/ws).real
P(f"controle R_exact(0+) = {R_exact(0.0):.6f} (attendu 1)")

# simulation directe
n = 3000
dE = (E1-y0)/n; E = y0 + dE*(np.arange(n)+0.5); wt = 3*E*dE
xi = np.sqrt(E**2-y0**2)
h0d = y0*(1-np.sum(wt/E))
eps = 1e-5
s0 = np.stack([y0/(2*E), np.zeros(n), xi/(2*E)], axis=1).ravel()
def rhs(t, s):
    s = s.reshape(n, 3)
    y = h0d + eps + 2*np.sum(wt*s[:, 0])
    ds = np.empty_like(s)
    ds[:, 0] = -2*xi*s[:, 1]
    ds[:, 1] = 2*(xi*s[:, 0] - y*s[:, 2])
    ds[:, 2] = 2*y*s[:, 1]
    return ds.ravel()
tt = np.linspace(0, 400, 801)
sol = solve_ivp(rhs, (0, 400), s0, method="DOP853", rtol=1e-11, atol=1e-14, t_eval=tt)
S = sol.y.reshape(n, 3, -1)
ysim = h0d + eps + 2*np.einsum("i,it->t", wt, S[:, 0, :])
Rsim = (ysim - y0)/eps
P(f"h0 discret - h0 continu = {h0d-h0:.2e} ; nfev={sol.nfev}")
P("  t      y0*t   R_sim       R_exact     R_pole     sim-exact")
maxdev = 0
for k, t in enumerate(tt):
    Re_ = R_exact(t)
    maxdev = max(maxdev, abs(Rsim[k]-Re_))
    if k % 40 == 0 or k in (1, 2, 4, 10):
        P(f" {t:6.1f} {y0*t:6.2f}  {Rsim[k]:.6f}  {Re_:.6f}  {R_pole(t):.6f}  {Rsim[k]-Re_:+.2e}")
P(f"ecart max |R_sim - R_exact| sur [0,400] : {maxdev:.2e} (chi(0) = {chi0:.4f})")
open(OUT, "w").write("\n".join(lines) + "\n")
