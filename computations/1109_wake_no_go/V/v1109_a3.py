"""Dossier 1109 - verifier V. A3: 'restoring-to-the-law' terms, linear (WKB) response.

Per plane-wave mode k (angle mu = k.p), variables (units of field):
  x = G0 a          longitudinal self-field of the displaced charge (G0 = 4 pi G rho_c)
  e                 longitudinal total field  -k.grad(dPhi)   (Phi is varied: auxiliary field)
  y = G0 a_perp     (transverse charge displacement makes no field and no drho: inert, ignored)
  F                 longitudinal Newtonian field of the external baryonic perturber
8 pi G * potential energy per mode (quadratic part):
  Vt = |e|^2 - 2 e (x+F) + x^T M x  + Q
with x^T M x = (1+nu_eff) x^2 for the U-term (M = U1'' p p + U1'/p (1 - p p)),
and the trial term Q = eta |R|^2, R = -grad Phi - U1'(p) phat:
  R_L = e - mL x , R_T = - mT x , mL = 1+nu_eff, mT = (nu_par-nu_perp) mu sqrt(1-mu^2).
Eliminate e (min), read: stiffness K (omega^2 = G0 K), coupling B (force on x per unit F),
static susceptibility chi = B/K (law: 1/nu_eff), baryon-baryon coefficient (Newton: -1).
"""
import numpy as np

def reduce(Q):
    """Q: 3x3 symmetric quadratic form in (e, x, F) added to the Newton+U form.
    returns K, B, Cff after minimising over e."""
    return Q

def effective(nu, mL, mT, eta, Qextra=None):
    # quadratic form in z=(e,x,F):  z^T A z
    A = np.zeros((3, 3))
    A[0, 0] = 1; A[0, 1] = A[1, 0] = -1; A[0, 2] = A[2, 0] = -1
    A[1, 1] = 1+nu
    # eta |e - mL x|^2 + eta mT^2 x^2
    A[0, 0] += eta; A[0, 1] += -eta*mL; A[1, 0] += -eta*mL; A[1, 1] += eta*mL**2 + eta*mT**2
    if Qextra is not None: A += Qextra
    # minimise over e
    Aee = A[0, 0]; Aer = A[0, 1:]
    S = A[1:, 1:] - np.outer(Aer, Aer)/Aee       # Schur complement, in (x,F)
    K = S[0, 0]; B = -S[0, 1]; Cff = S[1, 1]
    return K, B, Cff

def closed(nu, eta, mT):
    return nu*(1+eta*(1+nu))/(1+eta) + eta*mT**2, (1+eta*(1+nu))/(1+eta), -1/(1+eta)

# r = 50 kpc, from v1109_a1a2: nu_par=0.392, nu_perp=0.183
npar, nperp = 0.392, 0.183
print("=== check closed forms (numeric Schur vs analytic) ===")
for mu in [0.0, 0.5, 1/np.sqrt(2), 1.0]:
    nu = npar*mu**2 + nperp*(1-mu**2); mL = 1+nu; mT = (npar-nperp)*mu*np.sqrt(1-mu**2)
    for eta in [0, 1, 1e3]:
        K, B, C = effective(nu, mL, mT, eta)
        Kc, Bc, Cc = closed(nu, eta, mT)
        print(f"mu={mu:.3f} eta={eta:6g}: K={K:.5f} ({Kc:.5f}) B={B:.5f} ({Bc:.5f}) Cff={C:.5f} ({Cc:.5f})"
              f"  chi*nu={B/K*nu:.4f}  w2/w2_v26={K/nu:.4f}")

print("\n=== eta scan, mode k perp p (mu=0) and k // p (mu=1): saturation at 1+nu ===")
for eta in [0, 0.1, 1, 10, 1e2, 1e3, 1e4, 1e6]:
    out = []
    for mu, nu in [(0, nperp), (1, npar)]:
        K, B, C = effective(nu, 1+nu, 0.0, eta)
        out.append(f"mu={mu}: w2/w2_26={K/nu:.4f} B={B:.4f} chi*nu={B/K*nu:.4f}")
    _, _, C = effective(nperp, 1+nperp, 0, eta)
    print(f"eta={eta:8g}  " + "  ".join(out) + f"  G_eff(fast baryons)/G={-C:.2e}")

print("\n=== general theorem test: any symmetric Q(e,x) with Q(t)=0, grad Q(t)=0 on the law line t=(mL,1) ===")
rng = np.random.default_rng(1)
worst = 0
for _ in range(20000):
    nu = rng.uniform(0.01, 50)
    mL = 1+nu
    # most general symmetric 2x2 with null vector t: Q = A n n^T, n=(1,-mL); allow k-dependence via A
    A = 10**rng.uniform(-3, 8)*rng.choice([1, -1]) if rng.random() < 0.1 else 10**rng.uniform(-3, 8)
    n = np.array([1, -mL])
    Q = np.zeros((3, 3)); Q[:2, :2] = A*np.outer(n, n)
    if 1+A <= 0: continue                     # e-sector must stay bounded (Phi elliptic)
    K, B, C = effective(nu, mL, 0, 0, Q)
    worst = max(worst, (K/nu)/(1+nu))
    assert abs(B/K*nu-1) < 1e-6
print(f"max over random trials of (w2/w2_v26)/(1+nu) = {worst:.6f}  (theorem: <= 1)")

print("\n=== outside the class: cross term 2b e x = charge active AND passive grav. mass x B=(1-b) ===")
print("c chosen so the observable static law e_s = F(1+1/nu) is kept; Newton for baryons kept (a=0)")
for b in [0, -10, -100]:
    nu = nperp; B = 1-b
    c = nu*B**2 - 1 - nu + B**2               # K = 1+nu+c-B^2 = nu B^2
    Q = np.zeros((3, 3)); Q[0, 1] = Q[1, 0] = b; Q[1, 1] = c
    K, Bn, C = effective(nu, 1+nu, 0, 0, Q)
    es = 1 + Bn*Bn/K
    t = np.array([1+nu, 1.0]); gradQ = Q[:2, :2] @ t
    print(f"b={b:5g}: B={Bn:6.1f} w2/w2_26={K/nu:9.1f} (=B^2)  e_s/F={es:.4f} (law {1+1/nu:.4f})"
          f"  Cff={C:.2f}  gradQ on law line={gradQ} (nonzero: not 'nul a l equilibre')")
