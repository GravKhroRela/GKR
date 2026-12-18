"""V_1211 Q1/Q2/Q5 analytic checks (units a0 = 1, G = 1 where relevant).
Independent code; E/ never read."""
import numpy as np
from scipy.optimize import brentq
from gkr_law import solve_x, vprime, A0_KPC, G_KPC

np.set_printoptions(precision=6)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ---------------------------------------------------------------- Q1
P("=== Q1: postulate <=> U1''(0)=1 <=> V''(0)=0 ===")
def U1_closed(p):
    s = np.sqrt(1 - p)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
for h in [1e-2, 1e-3, 1e-4]:
    d2 = (U1_closed(2*h) - 2*U1_closed(h) + U1_closed(0.0)) / h**2  # one-sided, O(h)
    P(f"  U1''(0) one-sided FD h={h:g}: {d2:.6f}   (V''(0)=U1''(0)-1 = {d2-1:+.2e})")
p = np.array([1e-3, 1e-2, 0.1])
V = U1_closed(p) - p**2/2
P("  V(p)/(p^3/3):", V/(p**3/3), " -> 1 (V = p^3/(3a0)+..., tangent to 0 at 2nd order)")
# chain rule: U_pol(P) = (4piG)^-1 U1(4piG P)  =>  U_pol''(0) = 4piG U1''(0)
k = 4*np.pi*G_KPC  # any constant
Upol = lambda Pp: U1_closed(k*Pp)/k
hP = 1e-4/k
d2P = (Upol(2*hP) - 2*Upol(hP) + Upol(0.0))/hP**2
P(f"  U_pol''(0)/(4piG) = {d2P/k:.5f} (FD, O(h)) -> U_pol''(0)=4piG(1+eps) <=> U1''(0)=1+eps <=> V''(0)=eps")

# Rotor representation: F_chi(y) = y^2/2 + y^3 + chi*(1/27 - (y^2+1/9)^{3/2})
P("\n=== Q1: rotor function, exchange weight chi = 1+eps_p ===")
def Fp(y, chi):   # F'(y)
    return y + 3*y**2 - chi*3*y*np.sqrt(y**2 + 1/9)
def Fpp0(chi):
    return 1 - chi
for chi in [1.0, 0.99, 1.01]:
    yy = 1e-4
    fd = (Fp(yy, chi) - Fp(-yy, chi))/(2*yy) if True else None
    P(f"  chi={chi}: F''(0) analytic {Fpp0(chi):+.4f}, FD {fd:+.6f}")
# law from rotor rep (B = 6 a0): g_b = 2B F'(y), g = B (y + F'(y)), q = B(y - F'(y))
B = 6.0
def rotor_law_curve(chi, ys):
    gb = 2*B*Fp(ys, chi); g = B*(ys + Fp(ys, chi)); return gb, g
P("  effective eps of rotor rep: lim g_b/q (y->0) vs 2(1-chi)/chi:")
for chi in [0.999, 0.99, 0.95]:
    ys = 1e-9
    gb, g = rotor_law_curve(chi, ys); q = g - gb
    P(f"    chi={chi}: g_b/q = {gb/q:.6e}   2(1-chi)/chi = {2*(1-chi)/chi:.6e}   g/g_b -> {g/gb:.4f}")
P("  pepites p.13 check: chi=0.99 -> g/g_b -> (1+f2)/(2 f2) =", (1+0.01)/(2*0.01), "(pepites: 50.5)")
# chi=1: rotor rep must coincide with v26 law (check)
ys = np.logspace(-4, -0.9, 7)
gb, g = rotor_law_curve(1.0, ys)
x_v26 = solve_x(gb, 0.0)
P("  chi=1: max |g_rotor - (g_b + x_v26)|/g =", np.max(np.abs(g - gb - x_v26)/g))
# compare rotor deformation with minimal deformation eps q^2/2, eps = 2(1-chi)/chi
P("  rotor-deformed (chi) vs minimal deformation (eps=2(1-chi)/chi): g ratio at given g_b")
for chi in [0.999, 0.99]:
    eps = 2*(1-chi)/chi
    # solve rotor law for given g_b by root finding in y
    for gbt in [1e-6, 1e-4, 1e-2, 1e-1, 1.0]:
        yr = brentq(lambda yv: 2*B*Fp(yv, chi) - gbt, 1e-14, 1e3)
        g_rot = B*(yr + Fp(yr, chi))
        g_min = gbt + solve_x(np.array([gbt]), eps)[0]
        g_0 = gbt + solve_x(np.array([gbt]), 0.0)[0]
        P(f"    chi={chi} g_b={gbt:g}: g_rot/g_min = {g_rot/g_min:.6f}   g_min/g_(eps=0) = {g_min/g_0:.4f}")
# best a0 rescaling of the minimal deformation to the rotor deformation
from scipy.optimize import minimize_scalar
gbs = np.logspace(-6, 0, 25)
for chi in [0.999, 0.99, 0.95]:
    eps = 2*(1-chi)/chi
    yr = np.array([brentq(lambda yv: 2*B*Fp(yv, chi) - gg, 1e-14, 1e3) for gg in gbs])
    g_rot = B*(yr + Fp(yr, chi))
    def cost(la):
        a = 10**la
        g_m = gbs + a*solve_x(gbs/a, eps/1.0)   # eps is dimensionless: law eps q + a V'(q/a)/... (see note)
        return np.max(np.abs(np.log10(g_m/g_rot)))
    r = minimize_scalar(cost, bounds=(-0.2, 0.2), method="bounded")
    P(f"    chi={chi}: rotor deformation = minimal deformation (eps={eps:.4f}) with a0'={10**r.x:.5f} a0 to max |dlog g| = {r.fun:.2e} dex for g_b in [1e-6,1] a0")
P("  Note: for chi>1 (eps_p>0) F''(0)<0 -> eps<0 (spontaneous branch); Ksat=72/chi>=72 implies chi<=1, i.e. eps>=0 only.")

# Genericity: a cubic deformation c3 p^3 only rescales a0 in weak field
P("\n=== Q1: genericity of eps p^2/2 (weak field) ===")
for c3 in [0.05, -0.05]:
    # V -> V + c3 p^3 ; weak field law: q^2 (1 + 3 c3) = g_b  -> a0' = 1/(1+3c3)
    a0p = 1/(1 + 3*c3)
    for gbt in [1e-5, 1e-3]:
        x = brentq(lambda xv: vprime(xv) + 3*c3*xv**2 - gbt, 0, 0.99)
        xr = a0p*solve_x(np.array([gbt/a0p]), 0.0)[0]
        P(f"  c3={c3:+}: g_b={gbt:g}: q(deformed)/q(v26 with a0'={a0p:.4f}) = {x/xr:.6f}")
P("  Non-regular deformations (not covered): c1|p| -> dead zone q=0 for g_b<c1; p^2 ln p (decentred spheres, 1200) -> eps_eff runs with log field.")

# ---------------------------------------------------------------- Q2
P("\n=== Q2: regimes of the deformed law ===")
for eps in [0.01, 0.05]:
    P(f"  eps=+{eps}: g/g_b at small g_b vs 1+1/eps={1+1/eps:.3f}")
    for gbt in [eps**2*1e-3, eps**2*1e-1, eps**2, eps**2*10, 1e-2]:
        x = solve_x(np.array([gbt]), eps)[0]
        x0 = solve_x(np.array([gbt]), 0.0)[0]
        P(f"     g_b/(eps^2 a0)={gbt/eps**2:9.3g}: g/g_b={(gbt+x)/gbt:9.3f}  g/g(eps=0)={(gbt+x)/(gbt+x0):.4f}")
# end of plateau: r_eps = r_M/eps
Mb = 6e10
rM = np.sqrt(G_KPC*Mb/A0_KPC)
P(f"  M_b=6e10 Msun: r_M = {rM:.2f} kpc; plateau ends near r_M/eps:")
for eps in [0.01, 0.05, 0.2]:
    r = np.array([50, 100, 300, 1000.0])
    yb = (rM/r)**2
    v = np.sqrt((yb + solve_x(yb, eps))*A0_KPC*r)
    v0 = np.sqrt((yb + solve_x(yb, 0.0))*A0_KPC*r)
    P(f"   eps=+{eps}: r_M/eps={rM/eps:7.1f} kpc; v/v(eps=0) at r=50,100,300,1000 kpc:", np.round(v/v0, 4))
for eps in [-0.01, -0.05]:
    s0 = 1/(1 - eps/2); xs = 1 - s0**2
    V_closed = lambda pp: U1_closed(pp) - pp**2/2
    Vmin = V_closed(xs) + eps*xs**2/2
    P(f"  eps={eps}: spontaneous |q*|/a0 = {xs:.6f} (approx |eps|={abs(eps)}); V_eps(q*) = {Vmin:.3e} a0^2 (approx -|eps|^3/6 = {-abs(eps)**3/6:.3e})")
    r = np.array([50, 100, 300, 1000.0])
    yb = (rM/r)**2
    x = solve_x(yb, eps); x0 = solve_x(yb, 0.0)
    v = np.sqrt((yb + x)*A0_KPC*r); v0 = np.sqrt((yb + x0)*A0_KPC*r)
    Mc = x*A0_KPC*r**2/G_KPC
    P(f"   v/v(eps=0) at 50,100,300,1000 kpc: {np.round(v/v0,4)};  charge mass M_c(<r)=q r^2/G [Msun]: {Mc}")
P("  Sensitivity, deep regime: q = sqrt(a0 g_b) - eps a0/2 + O(eps^2):  dg/g = -eps/(2 sqrt(y)) (y=g_b/a0, y>>eps^2)")
for y in [1e-4, 1e-2]:
    for eps in [0.01, -0.01, 0.001]:
        g = y + solve_x(np.array([y]), eps)[0]; g0 = y + solve_x(np.array([y]), 0.0)[0]
        P(f"    y={y:g} eps={eps:+}: dg/g exact {g/g0-1:+.4f}  first-order -eps/(2 g0) = {-eps/(2*g0):+.4f}")
P("  -> a point measured to fractional precision f at y bounds |eps| < ~ 2 f sqrt(y)/ (q/g)")

# ---------------------------------------------------------------- Q5 / pepites numbers
P("\n=== Q5: pepites numbers ===")
for eps in [0.01, -0.01]:
    for y in [1e-2, 1e-4, 1e-6]:
        g = y + solve_x(np.array([y]), eps)[0]; g0 = y + solve_x(np.array([y]), 0.0)[0]
        P(f"  eps={eps:+}: y={y:g}: g/g_law = {g/g0:.4f}")
P("  R346: 'raideur trop forte de 1 pc' = eps=+0.01 (protocol eps) -> -38 pc at 1e-4: reproduced. In pepites notation: chi = 2/(2+eps) = {:.6f}, eps_p = chi-1 = {:.5f}".format(2/2.01, 2/2.01-1))
chi_thr = 0.9999327
for name, eps_thr in [("eps=2(1-chi)/chi", 2*(1-chi_thr)/chi_thr), ("eps=1-chi", 1-chi_thr)]:
    # field y at which q_eps/q_0 = 0.99
    f = lambda ly: solve_x(np.array([10**ly]), eps_thr)[0]/solve_x(np.array([10**ly]), 0.0)[0] - 0.99
    ly = brentq(f, -12, 0)
    P(f"  chi>=0.9999327 with {name}: eps_max={eps_thr:.4e}; 99% of supplement holds down to y={10**ly:.3e} (r = {10**(-ly/2):.1f} r_M for a point mass)")
for y in [1e-4, 1e-5]:
    f = lambda e: solve_x(np.array([y]), e)[0]/solve_x(np.array([y]), 0.0)[0] - 0.99
    e99 = brentq(f, 1e-8, 0.5)
    P(f"  99% of deep supplement at y={y:g}: eps <= {e99:.4e}  -> chi >= {2/(2+e99):.7f}")

open("q1q2_theory_output.txt", "w").write("\n".join(out) + "\n")
