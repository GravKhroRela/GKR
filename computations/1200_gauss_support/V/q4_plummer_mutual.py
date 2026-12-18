"""Q4: mutual energy of two charge groups (Plummer spheres) in the same domain (lambda=1).
Energy of the charge, gravity included (units G = a0 = 1):
   E = (1/4pi) int [ U1(|q|) - |q|^2/2 ] dV = (1/4pi) int V(|q|) dV ,  q = q_A + q_B
   (support quadratic part +|q|^2/(8 pi G) cancels the self-gravity -|q|^2/(8 pi G))
Mutual: E_mut(d) = (1/4pi) int [V(|qA+qB|) - V(|qA|) - V(|qB|)] dV.
Four-configuration test: A at 0 or R, B at 4R or 3R  ->  DE = E_mut(4R) + E_mut(2R) - 2 E_mut(3R).
Checks: quadratic support alone gives +G mA mB/d (large d); gravity alone gives the opposite.
"""
import numpy as np
out = []; P = out.append

def V_exact(p):
    p = np.minimum(p, 1-1e-15)
    s = np.sqrt(1 - p)
    return p*p*(4*(2+s)/(3*(1+s)**2) - 1.0)     # U1 - p^2/2
def V_cubic(p): return p**3/3

def plummer_field(M, b, rho, z, z0):
    dz = z - z0; r2 = rho*rho + dz*dz
    f = -M/(r2 + b*b)**1.5
    return f*rho, f*dz          # (q_rho, q_z), pointing to the centre

# quadrature grid: rho in [0, inf) via rho = L t/(1-t); z in (-inf, inf) via sinh map centred between groups
def grid(d, b, n_rho=700, n_z=1400):
    L = max(b, 0.25*d)
    t, wt = np.polynomial.legendre.leggauss(n_rho); t = 0.5*(t+1); wt = 0.5*wt
    rho = L*t/(1-t); wrho = wt*L/(1-t)**2
    u, wu = np.polynomial.legendre.leggauss(n_z)
    umax = np.arcsinh(2000*max(d, b)/L)
    u = u*umax; wu = wu*umax
    zc = d/2
    z = zc + L*np.sinh(u); wz = wu*L*np.cosh(u)
    RHO, Z = np.meshgrid(rho, z, indexing='ij'); W = np.outer(wrho*2*np.pi*rho, wz)
    return RHO, Z, W

def mutual(MA, MB, b, d, Vf, n=(700, 1400)):
    RHO, Z, W = grid(d, b, *n)
    ar, az = plummer_field(MA, b, RHO, Z, 0.0)
    br_, bz = plummer_field(MB, b, RHO, Z, d)
    qa = np.hypot(ar, az); qb = np.hypot(br_, bz); qt = np.hypot(ar+br_, az+bz)
    E3 = np.sum(W*(Vf(qt) - Vf(qa) - Vf(qb)))/(4*np.pi)
    E2 = np.sum(W*(ar*br_ + az*bz))/(4*np.pi)       # quadratic support cross term (+), gravity = -E2
    return E3, E2

b = 1.0
qmax_coef = 2/(3*np.sqrt(3))   # max Plummer field = qmax_coef * G M / b^2
P("Convergence check (qmax=0.1 a0, d=6b): grid doubling")
M = 0.1/qmax_coef
for n in [(350, 700), (700, 1400), (1400, 2800)]:
    e3, e2 = mutual(M, M, b, 6.0, V_exact, n)
    P(f"  grid {n}: E_mut(V exact)={e3:.10e}  quad cross={e2:.10e}")

P("\nQuadratic cross term vs G mA mB / d (support +; gravity is its negative, so the sum is 0 at second order):")
for d in [4, 8, 16, 32]:
    e3, e2 = mutual(M, M, b, d, V_cubic)
    P(f"  d={d:3d} b: cross={e2:.8e}  G M^2/d={M*M/d:.8e}  ratio={e2/(M*M/d):.6f}")

for qmax in [0.01, 0.1, 0.5]:
    M = qmax/qmax_coef
    P(f"\nqmax = {qmax} a0 per group (M = {M:.4f} in G=a0=b=1 units), equal masses")
    P("   d/b     E_mut(V exact)     E_mut(cubic)      ratio to G M^2/d    E_mut*d^3 (cubic)")
    res = {}
    for d in [2, 3, 4, 6, 8, 9, 12, 16, 24, 32, 48]:
        ee, _ = mutual(M, M, b, d, V_exact); ec, _ = mutual(M, M, b, d, V_cubic)
        res[d] = (ee, ec)
        P(f"  {d:5.1f}  {ee:+.6e}  {ec:+.6e}   {ee/(M*M/d):+.4e}        {ec*d**3:+.6e}")
    # power law slope at large d
    ds = np.array([16, 24, 32, 48]); ec = np.array([res[x][1] for x in ds])
    sl = np.polyfit(np.log(ds), np.log(np.abs(ec)), 1)[0]
    P(f"  large-d power law of |E_mut| (cubic): d^{sl:.3f}")
    for R in [2, 3, 4]:
        if 4*R in res or True:
            vals = {}
            for dd in (2*R, 3*R, 4*R):
                if dd not in res:
                    res[dd] = (mutual(M, M, b, dd, V_exact)[0], mutual(M, M, b, dd, V_cubic)[0])
            DEe = res[4*R][0] + res[2*R][0] - 2*res[3*R][0]
            DEc = res[4*R][1] + res[2*R][1] - 2*res[3*R][1]
            P(f"  four-config R={R}b: DE(V exact)={DEe:+.4e}  DE(cubic)={DEc:+.4e}  "
              f"DE/(G M^2/(12R))={DEe/(M*M/(12*R)):+.4e}   [gravity alone: -1, support^2 alone: +1]")

# unequal masses: scaling with mA, mB
P("\nUnequal masses (cubic, d=16b, qmax of A=0.1): scaling of E_mut with mB")
MA = 0.1/qmax_coef
for f in [0.25, 0.5, 1.0, 2.0]:
    ec, _ = mutual(MA, f*MA, b, 16.0, V_cubic)
    P(f"  mB/mA={f}: E_mut={ec:+.6e}   E_mut/(mA mB (mA+mB))={ec/(MA*f*MA*(MA+f*MA)):+.6e}")
P("\nPoint-mass far-zone estimate: near each source the cross term averages to 2|q_A||q_B|^2 >0 ;"
  " in the region between the groups |q_A+q_B| < |q_A|+|q_B| (negative contribution).")
open('/home/claude/gkr/dossier_1200/V/q4_plummer_mutual_output.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
