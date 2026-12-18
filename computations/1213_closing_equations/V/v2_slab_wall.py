"""V-1213 / Q1, Q3, Q5: where does the reaction of the support go?  1-D slab check (planar symmetry).

Units 4 pi G = 1, a0 = 1.  Slice = segment [-L, L], neutral box (integral of rho - rhobar = 0, as on a periodic slice).
P = -phi', phi'' = rho - rhobar  =>  P' = -(rho - rhobar), P(-L) = P(L) = 0.
X = lam(x) P (P_vac = 0), L_II = -U(|X|) + Lambda (rho - rhobar - phi''),  U = calU1.
phi-equation: Lambda'' = -S',  S = lam U'(lam|P|) sgn P ;  choose Lambda' = -S  (no applied uniform field).
Particle-style support force on the charge: F_c = int rho Lambda' dx.
Translation (Noether) identity on the slice:  int (rho - rhobar) Lambda' dx = int (dL_II/dlam) lam' dx = W
  -> the net support force on the charge is carried by the gradient of lam: it is a force between the charge and
     the state field u (the wall); field-style force on u = -(dL_II/du) u' = -(dL_II/dlam) lam'  (sums to zero).
With lam = 1 everywhere: int (rho - rhobar) Lambda' dx = 0 (support cannot push the charge as a whole).
"""
import numpy as np

def dU1(p):
    s = np.sqrt(1.0 - p)
    return p + 2*p*(1/s - 1)

L = 30.0; N = 600001
x = np.linspace(-L, L, N); dx = x[1]-x[0]
integ = lambda f: np.trapezoid(f, x)

def run(lam, rho_c, label):
    rhobar = integ(rho_c)/(2*L)                 # neutral box
    dr = rho_c - rhobar
    P = -np.concatenate(([0.0], np.cumsum(0.5*(dr[1:]+dr[:-1]))*dx))
    P -= P[-1]*(x+L)/(2*L)                      # remove tiny quadrature drift so that P(L)=0
    X = lam*P
    S = lam*dU1(np.abs(X))*np.sign(P)
    Lp = -S
    lamp = np.gradient(lam, dx)
    dLdlam = -dU1(np.abs(X))*np.abs(P)          # d/dlam of -U(lam|P|)
    lhs = integ(dr*Lp)
    W = integ(dLdlam*lamp)
    Fc = integ((dr+rhobar)*Lp)                  # particle-style, includes the rhobar part
    print(f"[{label}] max|X| = {np.max(np.abs(X)):.3f}")
    print(f"   int (rho-rhobar) Lambda' = {lhs:+.6e}   W = int dL/dlam lam' = {W:+.6e}   diff = {lhs-W:.1e}")
    print(f"   rhobar part: -rhobar int S = {-rhobar*integ(S):+.6e} ;  F_c (particle style) = {Fc:+.6e}")
    print(f"   force on u (field style) = {-W:+.6e}   ->  F_c(field style) + F_u = {lhs - W:+.1e}")
    C = integ(S)/(2*L)                          # periodic slice: Lambda single-valued => Lambda' = -S + <S>
    Fc_per = integ((dr+rhobar)*(-S + C))
    print(f"   periodic Lambda (Lambda' = -S + <S>): F_c (particle style) = {Fc_per:+.6e}  (= W : rhobar part vanishes)")
    return Fc

# charge: offset Gaussian lump (asymmetric w.r.t. the domain) -> net support force non zero
rho_c = 0.08*np.exp(-0.5*((x-2.0)/1.5)**2) + 0.02*np.exp(-0.5*((x+3.0)/4.0)**2)
lam_wall = 0.5*(np.tanh((x+12)/1.0) - np.tanh((x-9)/1.0))     # asymmetric domain [-12, 9], walls of width 1
lam_one = np.ones_like(x)
print("== domain with walls (lam -> 0 outside) ==")
run(lam_wall, rho_c, "wall")
print("== uniform polarised phase (lam = 1 everywhere) ==")
run(lam_one, rho_c, "lam=1")
print("== symmetric charge in symmetric domain ==")
rho_s = 0.08*np.exp(-0.5*(x/1.5)**2)
lam_s = 0.5*(np.tanh((x+10)/1.0) - np.tanh((x-10)/1.0))
run(lam_s, rho_s, "sym")
