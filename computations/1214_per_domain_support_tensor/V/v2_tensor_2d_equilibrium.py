"""V-1214 / Q4 test (a): full Stage-II stress, NON-spherical static equilibrium of the supported charge.

Slice: 2D periodic, flat (units 4 pi G = 1, a0 = 1).  lambda = 1, kappa = 0, bounded-domain branch n_vac = 0
(mu active), so P_vac is TRANSVERSE and nonzero (non-spherical).  Clock: g_T = grad Xi with Xi arbitrary; it only
shifts mu -> nu = mu - Xi (checked analytically, dropped).

Equilibrium (derived in V_1214.md, Q4): S = calU1'(|X|) Xhat = -grad Lambda_rhobar (curl-free), and with
Poisson Lap Phi = rho_b + rho_c - <.>, condensate at rest grad Phi = grad Lambda_rhobar
  <=>  div[ (g - psi(g)) grad Lambda / g ] = rho_b - <rho_b>,   g = |grad Lambda|,   X = -psi(g) grad Lambda / g
(AQUAL form, psi = inverse of calU1').  Solved by minimising the convex J[Lambda] = int F(g) + (rho_b-<rho_b>) Lambda.

Then, from (X, P_c = X_L, P_v = X_T, nu, Lambda_rhobar from its OWN equation, Phi from Poisson):
  T^II_ij = U' X_i X_j/|X| - d_ij U - 2 P_v(i d_j) nu + d_ij P_v.grad nu
            + 2 d_(i Lambda P_c,j) + d_ij[(Lambda - <Lambda>)(rho - rhobar) - grad Lambda . P_c]
  T^Psi_ij(static, on shell) = - rho (Lambda - <Lambda>) d_ij
  CHECK:  d_j (T^II + T^Psi)_ij + rho_c d_i Phi = 0.
Also: article tensor (no multiplier/metric term) and the V_1213 spherical formula (no P_v terms) for comparison;
Danskin check dE_II/drho_c(x) = -(Lambda - <Lambda>) in this non-spherical geometry; resolution study.
"""
import numpy as np
from scipy.optimize import minimize
from common2d import Grid, U1, dU1, psi_of_g

def baryons(G):
    def blob(M, x0, y0, sx, sy, th):          # smooth periodic bumps
        return M/(2*np.pi*sx*sy)*G.pgauss(x0, y0, sx, sy, th)
    return (blob(5.0, -6.0, -3.0, 1.3, 1.3, 0.0) + blob(2.5, 7.0, 2.0, 1.0, 1.0, 0.0)
            + blob(4.0, 0.0, 7.0, 4.0, 1.0, 0.5))

def F_of_g(g):
    q = psi_of_g(g)
    return g**2/2 - g*q + U1(q), q

def solve(N, L=40.0, verbose=True):
    G = Grid(N, L)
    rb = baryons(G); rbm = rb - rb.mean()
    def J(lv):
        Lam = lv.reshape(N, N)
        gr = G.grad(Lam); g = np.sqrt(gr[0]**2 + gr[1]**2)
        F, q = F_of_g(g)
        fac = np.where(g > 0, 1 - q/np.maximum(g, 1e-300), 0.0)   # F'(g)/g = 1 - psi/g
        val = (F.sum() + (rbm*Lam).sum())*G.dA
        grad = (-G.div(fac*gr) + rbm)*G.dA
        return val, grad.ravel()
    # initial guess: Newtonian-like potential of the baryons
    x0 = G.inv_lap(rb).ravel()
    res = minimize(J, x0, jac=True, method="L-BFGS-B",
                   options=dict(maxiter=60000, maxcor=50, ftol=1e-30, gtol=1e-15, maxfun=120000))
    Lam = res.x.reshape(N, N); Lam -= Lam.mean()
    gr = G.grad(Lam); g = np.sqrt(gr[0]**2 + gr[1]**2)
    q = psi_of_g(g)
    fac = np.where(g > 0, 1 - q/np.maximum(g, 1e-300), 0.0)
    resid = -G.div(fac*gr) + rbm
    if verbose:
        print(f"  N={N}: L-BFGS nit={res.nit}, max|EL residual|/max rho_b = {np.abs(resid).max()/rb.max():.2e},"
              f" max g = {g.max():.3f}, max q = {q.max():.3f}")
    return G, rb, Lam, g, q, resid

def check(G, rb, LamSol, g, q, label=""):
    N = G.N
    gr = G.grad(LamSol)
    with np.errstate(invalid="ignore", divide="ignore"):
        Xh = np.where(g > 0, -gr/np.maximum(g, 1e-300), 0.0)
    X = q*Xh                                   # X = -psi(g) grad Lambda/g
    divX = G.div(X)
    rhobar = 1.5*np.abs(divX).max() + 0.05      # any constant; keeps rho_c > 0
    rho = rhobar - divX                         # D.X = D.P_c = -(rho - rhobar)  (n_vac = 0)
    phi_c = G.inv_lap(rho - rho.mean())
    Pc = -G.grad(phi_c)                         # = longitudinal part of X
    Pv = X - Pc                                 # transverse
    S = dU1(q)*Xh                               # calU1'(|X|) Xhat   (lambda = 1, kappa = 0)
    LamR = G.inv_lap(-G.div(S))                 # Lambda_rhobar from its own equation  Lap L = -D.S
    nu = -LamR                                  # P_vac equation, transverse projection: U' Xhat = grad nu
    # Poisson for the total potential (4 pi G = 1)
    Phi = G.inv_lap(rb + rho)
    gPhi = G.grad(Phi)
    # diagnostics
    curlS = G.d(S[1], 0) - G.d(S[0], 1)
    print(f"  {label} max|D.P_v| = {np.abs(G.div(Pv)).max():.2e} ; |P_v|max/|P_c|max = "
          f"{np.sqrt((Pv**2).sum(0)).max()/np.sqrt((Pc**2).sum(0)).max():.3f} ; max|curl S|/max|S| = "
          f"{np.abs(curlS).max()/np.sqrt((S**2).sum(0)).max():.2e}")
    gLR = G.grad(LamR)
    print(f"  {label} equilibrium: max|grad Phi - grad Lambda_rhobar| / max|grad Phi| = "
          f"{np.sqrt(((gPhi-gLR)**2).sum(0)).max()/np.sqrt((gPhi**2).sum(0)).max():.2e}")
    gnu = G.grad(nu)
    Xn = np.sqrt((X**2).sum(0))
    Up = dU1(Xn); U = U1(Xn)
    LamC = LamR - LamR.mean()
    def T_full():
        T = np.zeros((2, 2, N, N))
        for i in range(2):
            for j in range(2):
                dij = 1.0 if i == j else 0.0
                T[i, j] = (Up*X[i]*Xh[j] - dij*U
                           - (Pv[i]*gnu[j] + Pv[j]*gnu[i]) + dij*(Pv*gnu).sum(0)
                           + (gLR[i]*Pc[j] + gLR[j]*Pc[i]) + dij*(LamC*(rho - rhobar) - (gLR*Pc).sum(0)))
        return T
    def T_art():      # article: U' X X/|X| - d U  (multiplier/metric term omitted, clock part dropped)
        T = np.zeros((2, 2, N, N))
        for i in range(2):
            for j in range(2):
                T[i, j] = Up*X[i]*Xh[j] - (1.0 if i == j else 0.0)*U
        return T
    def T_naive():    # same form but with P_c in place of X (i.e. ignoring the transverse vacuum polarisation)
        Pn = np.sqrt((Pc**2).sum(0)); Ph = Pc/np.maximum(Pn, 1e-300)
        T = np.zeros((2, 2, N, N))
        for i in range(2):
            for j in range(2):
                dij = 1.0 if i == j else 0.0
                T[i, j] = -(dU1(Pn)*Pc[i]*Ph[j] - dij*(Pn*dU1(Pn) - U1(Pn))) + dij*LamC*(rho - rhobar)
        return T
    def T_1213():     # V_1213 spherical formula -tau + d Lambda (rho - rhobar), tau = U' XX/|X| - d(|X|U' - U)
        T = np.zeros((2, 2, N, N))
        for i in range(2):
            for j in range(2):
                dij = 1.0 if i == j else 0.0
                T[i, j] = -(Up*X[i]*Xh[j] - dij*(Xn*Up - U)) + dij*LamC*(rho - rhobar)
        return T
    TPsi = -rho*LamC
    target = -rho*gPhi                       # d_j(T^II + T^Psi)_ij should equal -rho_c d_i Phi
    scale = np.sqrt((target**2).sum(0)).max()
    out = {}
    # smooth test vector fields for the weak form  int (d_j T_ij + rho d_i Phi) w_i = int (-T_ij d_j w_i + rho d_i Phi w_i)
    tests = []
    for (x0, y0, s0) in ((-6, -3, 2.0), (7, 2, 1.5), (0, 7, 2.5), (-2, 2, 3.0), (4, -6, 2.0), (-10, 8, 3.0)):
        w = np.exp(-((G.X-x0)**2 + (G.Y-y0)**2)/(2*s0**2))
        tests += [np.array([w, 0*w]), np.array([0*w, w])]
    mask = g > 0.15*g.max()          # away from the critical points of Lambda (cone points of |X|)
    for name, T in (("full (V_1214)", T_full()), ("V_1213 form, X=P_v+P_c", T_1213()),
                    ("same form with P_c only", T_naive()), ("article", T_art())):
        Tt = T.copy(); Tt[0, 0] += TPsi; Tt[1, 1] += TPsi
        divT = np.array([G.d(Tt[i, 0], 0) + G.d(Tt[i, 1], 1) for i in range(2)])
        err = np.sqrt(((divT - target)**2).sum(0))
        l2 = np.sqrt((err**2).sum()/((target**2).sum(0)).sum())
        wk = []
        for w in tests:
            gw = [G.grad(w[0]), G.grad(w[1])]
            lhs = (-(Tt[0, 0]*gw[0][0] + Tt[0, 1]*gw[0][1] + Tt[1, 0]*gw[1][0] + Tt[1, 1]*gw[1][1])
                   - (target*w).sum(0)).sum()*G.dA
            ref = (np.abs(target*w).sum(0)).sum()*G.dA
            wk.append(abs(lhs)/ref)
        out[name] = (err.max()/scale, l2, max(wk), err[mask].max()/scale)
        print(f"  {label} {name:26s}: strong max {err.max()/scale:.1e} | strong L2 {l2:.1e} |"
              f" strong max (|grad L|>0.15 max) {err[mask].max()/scale:.1e} | weak (12 test fields) max {max(wk):.1e}")
    # net force on the charge and on the baryons (periodic box): int rho_c grad Phi + int rho_b grad Phi = 0
    Fc = (rho*gPhi).sum((1, 2))*G.dA; Fb = (rb*gPhi).sum((1, 2))*G.dA
    print(f"  {label} int rho_c grad Phi = {Fc}, int rho_b grad Phi = {Fb}  (sum ~ 0; support force = -int rho_c grad Phi)")
    return dict(X=X, Pc=Pc, Pv=Pv, rho=rho, rhobar=rhobar, LamR=LamR, S=S, out=out)

def danskin(G, d):
    """dE_II/drho_c(x) = -(Lambda - <Lambda>) : perturb rho_c by a bump (uniform compensation through rhobar),
    first-order energy change at fixed P_v (P_v optimal => re-minimisation is second order)."""
    X, Pv, LamR = d["X"], d["Pv"], d["LamR"]
    E = lambda XX: U1(np.sqrt((XX**2).sum(0))).sum()*G.dA
    for (x0, y0) in ((-6.0, -3.0), (3.0, 0.0), (0.0, 7.0)):
        bump = np.exp(-((G.X-x0)**2 + (G.Y-y0)**2)/(2*0.8**2)); bump *= 1e-4/(bump.sum()*G.dA)
        dPc = -G.grad(G.inv_lap(bump - bump.mean()))
        dE = 0.5*(E(X + dPc) - E(X - dPc))
        pred = -((LamR - LamR.mean())*(bump - bump.mean())).sum()*G.dA
        print(f"  bump at ({x0:+.0f},{y0:+.0f}): dE_II = {dE:+.6e}, -int (Lambda-<Lambda>) d rho = {pred:+.6e},"
              f" ratio = {dE/pred:.6f}")

if __name__ == "__main__":
    print("Test (a): non-spherical equilibrium, lambda = 1, kappa = 0, n_vac = 0 (P_vac transverse, mu active)")
    for N in (64, 128, 192):
        G, rb, Lam, g, q, resid = solve(N)
        d = check(G, rb, Lam, g, q, label=f"[N={N}]")
        if N == 128:
            print("  Danskin check (non-spherical):")
            danskin(G, d)
