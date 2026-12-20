"""V1255 - Q5: nonlinear dipole. Rigid translation of the whole activity profile by D relative to the
(frozen) carriers and baryons. Pi, gradient energy and V_f are translation invariant; what changes:
latent heat of the carriers, E_rot (through M_h), field term B F(lam_D, w), cohesion (neglected, < 1e-6)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
import lib_dipole as LD
fn = sys.argv[1] if len(sys.argv) > 1 else 'prof_D.npz'
d = np.load(fn); m = Model('D', x=d['x']); U = m.U
u, M, Mtot = d['u'], d['M'], float(d['Mtot'])
Pr = LD.Profile(m, u, M, Mtot)
P0 = m.energy(u, M, parts=True)
xg = np.concatenate([np.linspace(1e-4, 2.5, 6000), np.linspace(2.5, 11.4, 3000)[1:]])
c, wc = np.polynomial.legendre.leggauss(160)
w = np.minimum(Pr.wfield(xg), 0.99)
dM = np.diff(M); xm = m.xm
def lamD(rr, Dx):
    # lam at points (r, cos) for a profile centred at D e_z
    rp = np.sqrt(rr[:, None]**2 - 2 * rr[:, None] * Dx * c[None, :] + Dx**2)
    return lam_of_u(Pr.us(np.minimum(rp, m.x[-1])))[0] * (rp < m.x[-1])
def energy(Dx):
    L = lamD(xg, Dx)
    F = L * v(w)[:, None] - (1 - L)**2 * (w**2)[:, None] / 2
    EF = U.B * np.trapezoid(xg**2 * (F @ wc / 2), xg)
    Lc = lamD(xm, Dx)
    lav = Lc @ wc / 2; hav = m.h(Lc) @ wc / 2
    Eb = -U.A * np.sum(dM * lav)
    Ih = U.A * np.sum(dM * hav)
    Er = m.zeta * Ih**2 / P0['If']
    return EF + Eb + Er, EF, Eb, Er, lav
E0 = energy(0.0)
print(f'check: Er(0)={E0[3]:.6f} vs {P0["Er"]:.6f}')
print(' D[kpc]   dE[E_u]       dEF          dEb          dEr       lam_min(carriers)  lam at Rc (near/far side)')
res = []
for Dk in (0, 5, 10, 20, 40, 60, 80, 100, 130, 160, 200, 250, 300, 350):
    Dx = Dk / U.Lkpc
    E, EF, Eb, Er, lav = energy(Dx)
    rc = Pr.xc
    ln = lam_of_u(Pr.us(abs(rc - Dx)))[0]; lf = lam_of_u(Pr.us(rc + Dx))[0]
    res.append((Dk, E - E0[0]))
    print(f' {Dk:5.0f}  {E-E0[0]:+.4e}  {EF-E0[1]:+.4e}  {Eb-E0[2]:+.4e}  {Er-E0[3]:+.4e}   {lav[dM>0].min():.5f}   {ln:.4f}/{lf:.4f}', flush=True)
res = np.array(res)
j = np.argmin(res[:, 1])
print(f'minimum of the frozen-matter energy at D ~ {res[j,0]:.0f} kpc, dE = {res[j,1]:+.3e} E_u = {res[j,1]*U.Eu:.2e} J')
# small-D check against the curvature of the l=1 problem: dE ~ (1/2) * D^2 * int x^2 u'^2 * Hbar /3 ...
