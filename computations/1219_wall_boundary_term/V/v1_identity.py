"""1219 / V - Q1 (and Q0 algebra). Extended wall identity with the dipole-layer term e_d = Ghat(q,lam) lam'.

General identity (any 1D Lagrangian L = 4 pi r^2 e(r,u,u',M,M')), off shell:
    int_a^b (u' E_u + M' E_M) / (4 pi r^2) dr = -F_gen,
    F_gen = htil(a) - htil(b) + int_a^b [ (2/r)(u' e_u' + M' e_M') + d_r e|expl ] dr ,  htil = e - u'e_u' - M'e_M'.
For a stationary sphere (E_u = E_M = 0, a -> 0, b -> inf) F_gen = 0; with e = e_base it is the 1216 identity
F = Pi(lam_c) + B + C - Jc (identical on charge-free walls; the latent heat cancels identically in htil).
Analytic claim (V):  F_gen[e_d] = int (2 lam'/r) (Ghat - q dGhat/dq) dr   (any lam-dependence, charge in the wall or not).
Checks:
 A. off-shell identity on arbitrary profiles (base + several e_d + cohesion);
 B. F_gen[e_d] = analytic formula;
 C. Ghat = sd2 q/4piG  <=>  latent heat sig*^2 -> sig*^2 + sd2 (same E_u, E_M pointwise; F_d = 0);
 D. Ghat ~ q^2: no volume source in u-equation where q ~ 1/r; source and charge force in the wall;
 E. cohesion cross term on a charge-free wall:  F_x = int (6 kappa/4piG) lam^2 lam' q^2 / r^2 dr.
"""
import numpy as np
from lib1219 import *

out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# arbitrary smooth profiles on [a,b]: wall overlapping the charge
a, b = 5.0, 900.0
r = np.linspace(a, b, 400001)
R, d = 300.0, 60.0
u = 1 / (1 + np.exp((r - R) / d)); up = -u * (1 - u) / d
rs, Nt = 150.0, 1.0e12
M = Nt * (1 - np.exp(-(r / rs)**2)) + 2e10 * r / b
Mp = Nt * 2 * r / rs**2 * np.exp(-(r / rs)**2) + 2e10 / b

forms = {
    "n=1  (sd2 q)":         lambda q, l: 3.0e4 * q / FOURPIG,
    "n=2  (k l q^2)":       lambda q, l: 50.0 * q**2 / FOURPIG,
    "n=1/2":                lambda q, l: 2.0e6 * np.sqrt(q) / FOURPIG,
    "n=2, lam-dep (l^2)":   lambda q, l: 50.0 * l**2 * q**2 / FOURPIG,
    "U1-based k l U1(q)":   lambda q, l: -80.0 * U1(q) / FOURPIG,
}

P("A. off-shell general identity  int w(u'E_u+M'E_M) = -F_gen  (units of Pi0)")
def check(e, name):
    Eu, EM = residuals(e, r, u, up, M, Mp)
    lhs = trap((up * Eu + Mp * EM) / (4 * np.pi * r**2), r)
    ht, ig = identity_terms(e, r, u, up, M, Mp)
    Fgen = ht[0] - ht[-1] + trap(ig, r)
    P(f"   {name:28s} lhs = {lhs/PI0: .6e}   -F_gen = {-Fgen/PI0: .6e}   rel.diff = {abs(lhs+Fgen)/max(abs(lhs),1e-300):.1e}")
    return Fgen
check(e_base, "base (1216)")
for k, Gh in forms.items():
    ed = make_e_dip(Gh)
    check(lambda *x, ed=ed: e_base(*x) + ed(*x), "base + e_d " + k)
check(lambda *x: e_base(*x) + e_kappa(*x), "base + cohesion kappa=0.1")
check(lambda *x: e_base(*x) + e_kappa(*x, kappa=3e3), "base + cohesion kappa=3e3")

P("\nB. dipole part:  F_gen[e_d]  vs analytic  int (2 lam'/r)(Ghat - q Ghat_q) dr   (Pi0)")
lam = lam_of_u(u); lp = lamu_of_u(u) * up; q = G * M / r**2
for k, Gh in forms.items():
    ed = make_e_dip(Gh)
    ht, ig = identity_terms(ed, r, u, up, M, Mp)
    Fd = ht[0] - ht[-1] + trap(ig, r)
    Gq = cs(lambda qq: Gh(qq, lam), (q,), 0)
    Fa = trap(2 * lp / r * (Gh(q, lam) - q * Gq), r)
    P(f"   {k:22s} F_gen = {Fd/PI0: .6e}   analytic = {Fa/PI0: .6e}   htil_d(ends) = {ht[0]/PI0:.1e},{ht[-1]/PI0:.1e}")

P("\nC. n = 1 form  <=>  latent heat shift sig*^2 -> sig*^2 + sd2")
sd2 = 3.0e4
ed1 = make_e_dip(lambda qq, l: sd2 * qq / FOURPIG)
e1 = lambda *x: e_base(*x) + ed1(*x)
def e_shift(r_, u_, up_, M_, Mp_):
    lam_ = lam_of_u(u_); rho_ = Mp_ / (4 * np.pi * r_**2)
    return e_base(r_, u_, up_, M_, Mp_) - lam_ * sd2 * rho_
Eu1, EM1 = residuals(e1, r, u, up, M, Mp)
Eu2, EM2 = residuals(e_shift, r, u, up, M, Mp)
sl = slice(10, -10)
P(f"   max|E_u(dip) - E_u(shift)| / max|E_u| = {np.max(np.abs(Eu1-Eu2)[sl])/np.max(np.abs(Eu2[sl])):.2e}")
P(f"   max|E_M(dip) - E_M(shift)| / max|E_M| = {np.max(np.abs(EM1-EM2)[sl])/np.max(np.abs(EM2[sl])):.2e}")
Ed = trap(4 * np.pi * r**2 * ed1(r, u, up, M, Mp), r)
Elh = -sd2 * trap(4 * np.pi * r**2 * lam * Mp / (4 * np.pi * r**2), r)
bnd = (4 * np.pi * r**2 * lam * sd2 * q / FOURPIG)[[0, -1]]
P(f"   E_d = {Ed:.6e}  ;  -sd2 int lam rho dV + boundary [r^2 lam G] = {Elh + bnd[-1] - bnd[0]:.6e}")

P("\nD. Ghat = k l q^2/4piG : u-equation source -(1/r^2) d_r(r^2 Ghat)|_lam and charge force G_q lam'")
kl = 50.0
Mf = 1e10 * r            # flat zone: q = G*1e10/r ~ 1/r
Mpf = 1e10 * np.ones_like(r)
qf = G * Mf / r**2
src = -(kl / FOURPIG) * (2 * qf**2 / r + 2 * qf * (G * Mpf / r**2 - 2 * qf / r))
P(f"   flat zone (q ~ 1/r): max|source| = {np.max(np.abs(src))/PI0:.2e} Pi0   (vanishes, as stated by the protocol)")
ed2 = make_e_dip(lambda qq, l: kl * qq**2 / FOURPIG)
Eu_a, _ = residuals(lambda *x: e_base(*x) + ed2(*x), r, u, up, Mf, Mpf)
Eu_b, _ = residuals(e_base, r, u, up, Mf, Mpf)
P(f"   numerical: max|E_u(with) - E_u(without)| / max|E_u| = {np.max(np.abs(Eu_a-Eu_b)[sl])/np.max(np.abs(Eu_b[sl])):.1e}")
qN = G * Nt / r**2
srcN = -(kl / FOURPIG) * (2 * qN**2 / r + 2 * qN * (-2 * qN / r))
P(f"   charge-free (q ~ 1/r^2) at r=300: source = {srcN[np.argmin(abs(r-300))]/PI0:+.3e} Pi0 (positive = cost: k>0 pushes INWARD)")
P("   but the identity integrand (2 lam'/r)(Ghat - q Ghat_q) = -(2 lam'/r) Ghat is nonzero even in the flat zone:")
P("   the push then acts through the force on the charge G_q lam' (charge equilibrium), not through u.")

P("\nE. cohesion cross term on a charge-free wall (r0 = 250, w = 100), Milky Way inventory")
r2 = np.linspace(250.0, 3000.0, 200001)
lam2, u2, up2, lamu2, lp2 = step(r2, 250.0, 100.0)
M2 = NMW * np.ones_like(r2); Mp2 = np.zeros_like(r2)
q2 = G * M2 / r2**2
for name, idx in [("cross", 0), ("quad", 1), ("bulk lam^3", 2)]:
    ef = lambda *x, idx=idx: e_kappa_parts(*x)[idx]
    ht, ig = identity_terms(ef, r2, u2, up2, M2, Mp2)
    P(f"   {name:10s}: F = {(ht[0]-ht[-1]+trap(ig, r2))/PI0:+.3e} Pi0")
Fx_an = trap(6 * KAPPA / FOURPIG * lam2**2 * lp2 * q2**2 / r2**2, r2)
P(f"   analytic cross term  int 6k/4piG lam^2 lam' q^2/r^2 = {Fx_an/PI0:+.3e} Pi0")

open(__file__.replace(".py", "_out.txt"), "w").write("\n".join(out) + "\n")
