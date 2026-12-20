"""V1260 - Q2/Q3 : courbure dipolaire R du transport (note §17) avec un piege de frequence Omega_T(r) centre
sur la matiere, sur le profil D fige. Unites reduites : Omega en sqrt(2 Pi0/chi), gain local p_loc = (w_r - T)^2.
e_trap(eps) = -int (w_r - T(|y|))^2 f(lam(x)) J d^3x (+ w_r^2 int f, constant) ; R_trap = 3 e''/N."""
import sys; sys.dont_write_bytecode = True
sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
from lib_dipole import Profile, xi_note, dxi_note, S3
d = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz')
mo = Model('D', x=d['x']); Pr = Profile(mo, d['u'], d['M'], float(d['Mtot'])); U = mo.U
A = Pr.R_analytic(); N = A['N']; wr = np.sqrt(Pr.p)
print(f"profil D fige : R = {A['R']:+.6f} (grad {A['grad']:+.5f}, champ {A['field']:+.5f}), N = {N:.6f}, w_r = sqrt(p) = {wr:.5f}")

def e_trap(Tfun, eps, x0=0.3, x1=5.05, nx=30001, nth=64):
    x = np.linspace(x0, x1, nx); c, wc = np.polynomial.legendre.leggauss(nth)
    X, Xp = xi_note(x)[:, None], dxi_note(x)[:, None]; cc = c[None, :]; xx = x[:, None]
    J = 1 + eps*Xp*cc
    yr = np.sqrt(xx**2*(1-cc**2) + (xx*cc + eps*X)**2)
    f = mo.f(lam_of_u(Pr.us(x))[0])[:, None]
    integ = (-(wr - Tfun(yr))**2 * f * J) @ wc/2
    return np.trapezoid(x**2*integ, x)

def R_trap(Tfun, eps=2e-3):
    return 3*(e_trap(Tfun, eps) + e_trap(Tfun, -eps) - 2*e_trap(Tfun, 0))/(N*eps**2)

# (1) rampe lineaire fictive du gain : p_loc = p - gam (r - R50)/L  <=> T = w_r - sqrt(p - gam (x - x50))  (petit gam)
x50 = 549.86/U.Lkpc
def T_lin(gam):
    return lambda y: wr - np.sqrt(np.maximum(Pr.p - gam*(y - x50), 1e-12))
print("\n(1) gradient lineaire du gain local, gamma = -L dp_loc/dr :")
for gam in (1e-7, 0.01, 0.05, 0.1, 0.2, 0.3):
    print(f"  gamma={gam:<6g} R_trap={R_trap(T_lin(gam)):+.5f}  R_total={A['R']+R_trap(T_lin(gam)):+.5f}")
# lineaire en gamma : seuil
r1 = R_trap(T_lin(0.1))/0.1
print(f"  pente dR/dgamma = {r1:.4f} -> seuil R_total=0 : gamma* = {-A['R']/r1:.4f}")
# (2) piege HPD : Omega_T monte de 0 (r < r_a) a T(R50)=t50*w_r par une rampe douce S3 sur [r_a, r_b]
print("\n(2) rampe de frequence nulle dans la matiere (r_a=200 kpc), T(r) = T_inf S3((r-200)/(r_b-200)) :")
for rb in (700., 900., 1400.):
    for t50 in (0.1, 0.3, 0.5, 1.0):
        sa = (549.86-200)/(rb-200); Tinf = t50*wr/S3(np.array(sa))
        Tf = lambda y, Ti=Tinf, rb=rb: Ti*S3((y*U.Lkpc-200)/(rb-200))
        Rt = R_trap(Tf)
        print(f"  r_b={rb:6.0f}  T(R50)/w_r={t50:4.2f}  R_trap={Rt:+.5f}  R_total={A['R']+Rt:+.5f}")
# (3) decalage gravitationnel : p_loc = p(1 - 2 Phi/c^2), Phi = -G M_tot / r hors matiere
Mtot = float(d['Mtot'])*A0*U.L**2/G + MB
Phi = lambda y: -G*Mtot/(y*U.L)
Tred = lambda y: wr - np.sqrt(Pr.p*(1 - 2*Phi(y)/C_LIGHT**2))
print(f"\n(3) decalage gravitationnel (Tolman) : R_trap = {R_trap(Tred, eps=2e-2):+.3e}")
# (4) echelle c/r : Omega_T = c/r  (T = (c/(r omega_D)) w_r)
omD = np.sqrt(1/16*Pr.p)/U.tc
Tc = lambda y: wr*C_LIGHT/(y*U.L*omD)
print(f"(4) Omega_T = c/r (sur profil fige, hors equilibre) : R_trap = {R_trap(Tc):+.4f}")
