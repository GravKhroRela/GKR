"""V1255 - Q4: can the dipole be stabilised? (frozen D profile, first order)
(a) transverse alignment stiffness K_perp = k_perp K_u (cost of grad u not parallel to the carriers' field):
    l=1 operator gets (1+k_perp) 2/x^2 ; note's displacement: 3e'' += 2 k_perp int u'^2 xi^2 dx.
(b) baryon-field gain -c B lam y_b^2 (reduced), i.e. -(c/4piG) lam g_b^2 : threshold c, and what it does elsewhere.
(c) displacement family with long ramps (any position-blind stiffness, e.g. the clock): gradient part -> 0.
(d) orbital rotation: gyroscopic threshold Omega^2 > |H1| (x-y pair only)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from lib1255 import *
import lib_dipole as LD

d = np.load('prof_D.npz'); m = Model('D', x=d['x']); U = m.U
Pr = LD.Profile(m, d['u'], d['M'], float(d['Mtot']))
KU, KP, Mm, Mf, Dm, V2 = Pr.l1_ops()
x = m.x[1:-1]; Vn = m.Vn[1:-1]
lam, lu, luu = Pr.lam[1:-1], Pr.lu[1:-1], Pr.luu[1:-1]
def mineig(K):
    return eigh(K, Mm, eigvals_only=True, subset_by_index=[0, 0])[0]
h0 = mineig(KU)
print(f'min H_1 (note model) = {h0:+.5f}')
# (a)
fa = lambda kp: mineig(KU + np.diag(Vn * kp * 2 / x**2))
kp_star = brentq(fa, 0.0, 50.0)
A = Pr.R_analytic()
xx = np.linspace(1e-3, 6, 200001)
u1 = Pr.us(xx, 1); X = LD.xi_note(xx)
I2 = np.trapezoid(u1**2 * X**2, xx)
print(f'(a) transverse stiffness: min H_1 = 0 at k_perp = {kp_star:.3f} (K_perp = {kp_star*4e29:.2e} J/m);'
      f' note displacement: R = {A["R"]:+.5f} + {2*I2/A["N"]:.4f} k_perp -> R=0 at k_perp = {-A["R"]*A["N"]/(2*I2):.3f}')
for kp in (0.5, 1.0, 2.0):
    K = KU + np.diag(Vn * kp * 2 / x**2)
    print(f'     k_perp={kp}: min H_1 = {mineig(K):+.5f}')
# (b) first order (frozen profile, note displacement): 3e'' += int x^2 2 c B y_b y_b' lam' xi^2
xx2 = np.linspace(0.52, 5, 20001)
ybx = U.yb(xx2); ybp = np.gradient(ybx, xx2)
lp2 = lam_of_u(Pr.us(xx2))[1] * Pr.us(xx2, 1)
Ib = np.trapezoid(xx2**2 * 2 * U.B * ybx * ybp * lp2 * LD.xi_note(xx2)**2, xx2)
c_est = -A['R'] * A['N'] / Ib
print(f'(b) baryon-field gain -c B lam y_b^2 (= -(c/4piG) lam g_b^2): first-order R = R0 + {Ib/A["N"]:.4e} c -> R = 0 at c ~ {c_est:.4g}')
for lab, y in (('MW at 180 kpc', U.yb(180 / U.Lkpc)), ('MW at R50=550 kpc', U.yb(550 / U.Lkpc)), ('MW at 8 kpc', U.yb(8 / U.Lkpc)),
               ('cluster, g_b ~ 0.05 a0', 0.05), ('cluster, g_b ~ 0.2 a0', 0.2)):
    print(f'     gain c B y_b^2 at lam=1 = {c_est*U.B*y**2:.3e} Pi0   ({lab}, y_b={y:.3e})')
rho_crit = 3 * (67.4e3 / 3.0857e22)**2 / (8 * np.pi * G)
print(f'     for scale: Pi0 = sig*^2 rho_nais, rho_nais = {U.rho0/rho_crit:.2f} rho_crit ; latent heat of the charge at R500 of a cluster (rho~500/3 rho_crit) ~ {500/3/(U.rho0/rho_crit):.0f} Pi0')
# self-consistent check with c = 2 c_est (profile re-solved with the new term)
from lib_fp import fixed_point
for cfac in (1.0, 2.0):
    mb = Model('D', x=m.x); mb.gext = -cfac * c_est * U.B * U.yb(m.x)**2
    ub, Mb = fixed_point(mb, d['u'].copy(), float(d['Mtot']))
    Pb = LD.Profile(mb, ub, Mb, float(d['Mtot']))
    hb = Pb.growth()[0]
    lamb = lam_of_u(ub)[0]; rr = m.x * U.Lkpc
    R50b = rr[np.argmax(lamb < 0.5)]
    print(f'     self-consistent, c = {cfac} x c_est: p = {Pb.p:.4f}, R50 = {R50b:.0f} kpc, min H_1 = {hb:+.5f}, R(note xi) = {Pb.R_analytic()["R"]:+.4f} (+ baryon term {cfac*c_est*Ib/A["N"]:+.4f})', flush=True)
# (c)
print('(c) long-ramp displacements (position-blind stiffness only enters through xi\'):')
for W in (0.5, 1.0, 2.0, 3.0):
    xi = lambda t, W=W: LD.S3((t - 0.52) / W) - LD.S3((t - 9.0) / 1.0)
    dxi = lambda t, W=W: LD.dS3((t - 0.52) / W) / W - LD.dS3((t - 9.0) / 1.0)
    R = Pr.R_analytic(xi=xi, dxi=dxi, xmax=10.5)
    print(f'     ramp width {W} L ({W*U.Lkpc:.0f} kpc): R = {R["R"]:+.4f} (grad {R["grad"]:+.4f}, field {R["field"]:+.4f})')
# (d)
Om = np.sqrt(-h0)
print(f'(d) gyroscopic stabilisation of the x-y pair needs Omega > sqrt(|H1|) c/L = {Om:.3f} c/L = {Om*C_LIGHT/U.L*1e3*KPC/1e3:.3e} km/s/kpc'
      f' ; wall speed at R50: {Om*550/U.Lkpc:.2f} c ; MW orbital Omega ~ 200 km/s / 20 kpc = 10 km/s/kpc')
