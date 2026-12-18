"""V-1214 / Q4 tests (b), (c): full Stage-II spatial stress in the GENERAL static case on a non-spherical 2D slice:
P_vac != 0, cohesion kappa != 0, lambda(x) variable, multipliers mu, Lambda_rhobar, clock multiplier Lambda,
smoothing ell (clock sector), latent heat, penalty.  Units 4 pi G = 1, a0 = 1, c = 1; W (density smoothing) = 1.

Stage-II Lagrangian (static, N = 1):
  L = -P_v.grad Xi - U_lam(|X|) - A + mu(-D.P_v) + Lr[rho - rhobar - Lap phi] + Lc[(1 - l^2 Lap) Xi - Phi_T]
      + lam rho s2 - pen lam - (k/2) lam |DX|^2 ,   X = P_v + lam P_c,  P_c = -grad phi,  rhobar = <rho> (slice mean)
Full stress (derived in V_1214.md, Q4), T_ij = -2 dL/dh^ij + h_ij L  incl. Christoffel terms of |DX|^2:
  T = 2 P_v(i d_j)Xi - d P_v.grad Xi + U' X_i X_j/|X| - d U - 2 P_v(i d_j)mu + d P_v.grad mu
      + 2 d_(i Lr P_c,j) + d[(Lr - <Lr>)(rho - rhobar) - grad Lr.P_c]
      - 2 l^2 d_(i Lc d_j)Xi + d[Lc (Xi - Phi_T) + l^2 grad Lc.grad Xi]
      + d[lam rho s2 - pen lam - A]
      + k lam [d_i X_m d_j X_m + d_m X_i d_m X_j] - d (k/2) lam |DX|^2
      - (1/2) d_m [A_mi X_j + A_mj X_i + A_im X_j + A_jm X_i - (A_ij + A_ji) X_m],   A_ij = k lam d_i X_j
Noether identity to check (II fields on shell, rho, lam, Phi_T external scalars):
  d_j T_ij = (Lr - <Lr>) d_i rho + s2 lam d_i rho + E_lam d_i lam - Lc d_i Phi_T
  E_lam = dL/dlam - d_m dL/d(d_m lam) = -dU/dlam|_X - U' Xhat.P_c + rho s2 - pen - (k/2)|DX|^2 + k P_c,j d_m(lam d_m X_j)
(b) branch mu = 0 (obstacle inactive, n_vac = -D.P_v != 0, Lc != 0);  (c) branch n_vac = 0 (P_v transverse, mu != 0).
Adding T^Psi = -rho(Lr - <Lr> + s2 lam) d_ij, T^u (u on shell: d_j T^u_ij = -E_lam d_i lam) and the clock part,
one gets d_j(T^II + T^Psi + T^u)_ij = -rho d_i(Lr + s2 lam) - Lc d_i Phi_T = -rho d_i Phi - Lc d_i Phi_T at equilibrium.
"""
import numpy as np
from scipy.optimize import minimize
from common2d import Grid, Ulam, dUlam, dUlam_dlam

L_BOX = 20.0
kap, s2, ell, pen, Acst = 0.4, 0.7, 0.8, 0.05, 0.3

def setup(N):
    G = Grid(N, L_BOX)
    X_, Y_ = G.X, G.Y
    gs = lambda x0, y0, sx, sy: G.pgauss(x0, y0, sx, sy)          # periodic, smooth
    rho = 0.02 + 0.25*gs(-3, -2, 1.6, 1.2) + 0.15*gs(4, 3, 1.2, 2.0) + 0.08*gs(0, 5, 3.0, 1.0)
    lam = 0.6 + 0.4*G.pgauss(-1, 0.5, np.sqrt(30), np.sqrt(14))            # lambda in [0.6, 1]
    PhiT = 0.15*np.cos(2*np.pi*X_/L_BOX)*np.sin(4*np.pi*Y_/L_BOX) + 0.1*gs(2, -4, 2.5, 2.5)
    return G, rho, lam, PhiT

def fields_common(G, rho, lam, PhiT):
    phi = G.inv_lap(rho - rho.mean())
    Pc = -G.grad(phi)
    Xi = G.helm(PhiT, ell)
    gT = G.grad(Xi)
    return Pc, Xi, gT

def DX(G, X):
    return np.array([[G.d(X[j], i) for j in range(2)] for i in range(2)])   # D[i,j] = d_i X_j

def energy_and_grad(G, X, lam, gTdotPv_grad=None):
    """E = int U_lam(|X|) + (k/2) lam |DX|^2 ; returns value and dE/dX (field)."""
    Xn = np.sqrt((X**2).sum(0))
    D = DX(G, X)
    E = (Ulam(Xn, lam).sum() + 0.5*kap*(lam*(D**2).sum((0, 1))).sum())*G.dA
    Xh = X/np.maximum(Xn, 1e-300)
    gX = dUlam(Xn, lam)*Xh - kap*np.array([sum(G.d(lam*D[i, j], i) for i in range(2)) for j in range(2)])
    return E, gX

def solve_b(G, rho, lam, PhiT):
    """mu = 0: minimise over P_v (free) int U + coh + P_v.g_T."""
    Pc, Xi, gT = fields_common(G, rho, lam, PhiT)
    N = G.N
    def f(v):
        Pv = v.reshape(2, N, N)
        X = Pv + lam*Pc
        E, gX = energy_and_grad(G, X, lam)
        E += (Pv*gT).sum()*G.dA
        return E, ((gX + gT)*G.dA).ravel()
    res = minimize(f, np.zeros(2*N*N), jac=True, method="L-BFGS-B",
                   options=dict(maxiter=50000, maxcor=40, ftol=1e-30, gtol=1e-16, maxfun=100000))
    Pv = res.x.reshape(2, N, N)
    mu = np.zeros((N, N))
    return Pc, Xi, gT, Pv, mu, res

def solve_c(G, rho, lam, PhiT):
    """n_vac = 0: P_v = curl psi, minimise over psi; mu from the longitudinal part."""
    Pc, Xi, gT = fields_common(G, rho, lam, PhiT)
    N = G.N
    m = np.sqrt(G.k2*(1 + kap*G.k2)); m[m == 0] = 1.0      # preconditioner: psi_hat = w_hat / m
    to_psi = lambda w: np.real(np.fft.ifft2(np.fft.fft2(w)/m))
    # P_v = curl psi + uniform vector b (the harmonic mode on the torus: divergence-free, not a curl; omitting it
    # leaves the uniform component of the P_v equation unsatisfied -- the 'uniform gradient' zero mode)
    def f(v):
        psi = to_psi(v[:N*N].reshape(N, N)); b = v[N*N:]
        Pv = G.curl_of_scalar(psi) + b[:, None, None]
        X = Pv + lam*Pc
        E, gX = energy_and_grad(G, X, lam)
        E += (Pv*gT).sum()*G.dA
        gv = gX + gT
        # chain rule: P_v = (d_y psi, -d_x psi) => dE/dpsi = -d_y gv_x + d_x gv_y
        gpsi = -G.d(gv[0], 1) + G.d(gv[1], 0)
        gb = gv.sum((1, 2))*G.dA
        return E, np.concatenate([(to_psi(gpsi)*G.dA).ravel(), gb])
    res = minimize(f, np.zeros(N*N + 2), jac=True, method="L-BFGS-B",
                   options=dict(maxiter=50000, maxcor=40, ftol=1e-30, gtol=1e-16, maxfun=100000))
    Pv = G.curl_of_scalar(to_psi(res.x[:N*N].reshape(N, N))) + res.x[N*N:][:, None, None]
    X = Pv + lam*Pc
    _, gX = energy_and_grad(G, X, lam)
    # P_v equation:  U' Xhat - k d_i(lam d_i X) = grad mu - g_T   (longitudinal part)
    mu = G.inv_lap(G.div(gX + gT))
    return Pc, Xi, gT, Pv, mu, res

def stress_and_check(G, rho, lam, PhiT, Pc, Xi, gT, Pv, mu, label):
    N = G.N
    X = Pv + lam*Pc
    Xn = np.sqrt((X**2).sum(0)); Xh = X/np.maximum(Xn, 1e-300)
    U = Ulam(Xn, lam); Up = dUlam(Xn, lam)
    D = DX(G, X)
    _, gX = energy_and_grad(G, X, lam)            # = U' Xhat - k d_i(lam d_i X)
    resid = gX + gT - G.grad(mu)                  # P_v equation residual (longitudinal + transverse)
    S = lam*gX                                     # support + cohesion
    Lr = G.inv_lap(-G.div(S))                     # Lap Lr = -D.S
    nvac = -G.div(Pv)
    Lc = G.helm(nvac, ell)                        # (1 - l^2 Lap) Lc = c^2 n_vac
    gLr, gmu, gXi, gLc = G.grad(Lr), G.grad(mu), G.grad(Xi), G.grad(Lc)
    LrC = Lr - Lr.mean()
    rhobar = rho.mean()
    Am = kap*lam*D                                 # A[i,j] = k lam d_i X_j
    D2 = (D**2).sum((0, 1))
    T = np.zeros((2, 2, N, N))
    for i in range(2):
        for j in range(2):
            dij = 1.0 if i == j else 0.0
            t = (Pv[i]*gXi[j] + Pv[j]*gXi[i]) - dij*(Pv*gXi).sum(0)
            t += Up*X[i]*Xh[j] - dij*U
            t += -(Pv[i]*gmu[j] + Pv[j]*gmu[i]) + dij*(Pv*gmu).sum(0)
            t += (gLr[i]*Pc[j] + gLr[j]*Pc[i]) + dij*(LrC*(rho - rhobar) - (gLr*Pc).sum(0))
            t += -ell**2*(gLc[i]*gXi[j] + gLc[j]*gXi[i]) + dij*(Lc*(Xi - PhiT) + ell**2*(gLc*gXi).sum(0))
            t += dij*(lam*rho*s2 - pen*lam - Acst)
            t += kap*lam*(D[i, 0]*D[j, 0] + D[i, 1]*D[j, 1] + D[0, i]*D[0, j] + D[1, i]*D[1, j]) - dij*0.5*kap*lam*D2
            chr_ = sum(G.d(Am[m, i]*X[j] + Am[m, j]*X[i] + Am[i, m]*X[j] + Am[j, m]*X[i]
                           - (Am[i, j] + Am[j, i])*X[m], m) for m in range(2))
            t += -0.5*chr_
            T[i, j] = t
    # sources
    coh_src = sum(Pc[j]*sum(G.d(lam*D[m, j], m) for m in range(2)) for j in range(2))
    Elam = (-dUlam_dlam(Xn, lam) - Up*(Xh*Pc).sum(0) + rho*s2 - pen - 0.5*kap*D2 + kap*coh_src)
    grho, glam, gPhiT = G.grad(rho), G.grad(lam), G.grad(PhiT)
    src = LrC*grho + s2*lam*grho + Elam*glam - Lc*gPhiT
    divT = np.array([G.d(T[i, 0], 0) + G.d(T[i, 1], 1) for i in range(2)])
    # off-shell Noether term of P_v (E^k = dL/dP_k = -resid_k):  + E^k d_m P_k - d_k(E^k P_m)
    E = -resid
    offs = np.array([sum(E[k]*G.d(Pv[k], m) for k in range(2)) - sum(G.d(E[k]*Pv[m], k) for k in range(2))
                     for m in range(2)])
    errc = np.sqrt(((divT - src - offs)**2).sum(0))
    scale = np.sqrt((src**2).sum(0)).max()
    err = np.sqrt(((divT - src)**2).sum(0))
    # variant without the Christoffel (cohesion metric-connection) terms, and article-like tensor
    chr_only = np.zeros((2, N, N))
    for i in range(2):
        for j in range(2):
            chr_only[i] += G.d(-0.5*sum(G.d(Am[m, i]*X[j] + Am[m, j]*X[i] + Am[i, m]*X[j] + Am[j, m]*X[i]
                                            - (Am[i, j] + Am[j, i])*X[m], m) for m in range(2)), j)
    err_noChr = np.sqrt(((divT - chr_only - src)**2).sum(0))
    # weak form with smooth test fields
    Tchr = np.zeros((2, 2, N, N))
    for i in range(2):
        for j in range(2):
            Tchr[i, j] = -0.5*sum(G.d(Am[m, i]*X[j] + Am[m, j]*X[i] + Am[i, m]*X[j] + Am[j, m]*X[i]
                                      - (Am[i, j] + Am[j, i])*X[m], m) for m in range(2))
    wk2 = []
    wk = []
    for (x0, y0, s0) in ((-3, -2, 1.5), (4, 3, 1.5), (0, 5, 2.0), (2, -4, 2.0), (-6, 6, 2.5)):
        w = np.exp(-((G.X-x0)**2 + (G.Y-y0)**2)/(2*s0**2))
        for comp in range(2):
            gw = G.grad(w)
            lhs = (-(T[comp, 0]*gw[0] + T[comp, 1]*gw[1]) - src[comp]*w).sum()*G.dA
            wk.append(abs(lhs)/(np.abs(src[comp]*w).sum()*G.dA))
            T2 = T - Tchr
            lhs2 = (-(T2[comp, 0]*gw[0] + T2[comp, 1]*gw[1]) - src[comp]*w).sum()*G.dA
            wk2.append(abs(lhs2)/(np.abs(src[comp]*w).sum()*G.dA))
    print(f"  {label}: P_v-eq residual max {np.abs(resid).max():.1e} (|P_v|max {np.sqrt((Pv**2).sum(0)).max():.3f},"
          f" |P_c|max {np.sqrt((Pc**2).sum(0)).max():.3f}, max|X|/lam {(Xn/lam).max():.3f}),"
          f" n_vac max {np.abs(nvac).max():.1e}, |Lc|max {np.abs(Lc).max():.1e}, |mu|max {np.abs(mu).max():.1e}")
    print(f"      full T      : strong max rel {err.max()/scale:.1e}, L2 rel "
          f"{np.sqrt((err**2).sum()/(src**2).sum()):.1e}, weak max rel {max(wk):.1e}")
    print(f"      full T incl. off-shell P_v term (exact Noether identity): strong max rel {errc.max()/scale:.1e}")
    print(f"      no Christoffel terms: strong max rel {err_noChr.max()/scale:.1e}, weak max rel {max(wk2):.1e}"
          f"  (=> these terms are required)")
    return err.max()/scale, max(wk)

if __name__ == "__main__":
    for N in (64, 128, 192):
        G, rho, lam, PhiT = setup(N)
        Pc, Xi, gT, Pv, mu, res = solve_b(G, rho, lam, PhiT)
        print(f"N={N} (b) mu = 0 branch: L-BFGS nit = {res.nit}")
        stress_and_check(G, rho, lam, PhiT, Pc, Xi, gT, Pv, mu, f"[N={N}] (b)")
        Pc, Xi, gT, Pv, mu, res = solve_c(G, rho, lam, PhiT)
        print(f"N={N} (c) n_vac = 0 branch: L-BFGS nit = {res.nit}")
        stress_and_check(G, rho, lam, PhiT, Pc, Xi, gT, Pv, mu, f"[N={N}] (c)")
