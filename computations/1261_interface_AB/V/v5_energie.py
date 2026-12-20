"""V1261 - cout energetique du terme de paroi (profil D auto-coherent) compare a la marge de formation 0,011405 E_u (note §26),
et ordre de grandeur pour naines / grandes galaxies / amas (halo isotherme : q^2/C / (sig*^2 rho) = V^2/sig*^2)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1261/V")
from v3_autocoherent import *
d0 = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz'); Mtot = float(d0['Mtot'])
E0 = None
for c in (0.0, 0.5, 1.08, 2.0, 5.2):
    m = ModelS('D', x=d0['x'], cS=c, gname='wall'); U = m.U
    u, M, dm = fixed_point_S(m, d0['u'].copy(), Mtot)
    P = m.energy(u, M, parts=True)
    if E0 is None: E0 = P['E']
    lam = lam_of_u(u)[0]; r = m.x * U.Lkpc
    Eg = P['Eg']
    print(f"c={c}: E-E(0) = {P['E']-E0:+.5f} E_u ; terme E_s = {P['Es']:.5f} E_u ; gradient {Eg:.5f} ; "
          f"E_s/(marge 0,011405) = {P['Es']/0.011405:.2f} ; (E-E0)/marge = {(P['E']-E0)/0.011405:+.2f}")
print("E_u =", f"{U.Eu:.4e} J")
sig = 248.0
for V in (10, 16.5, 30, 50, 100, 200, 300, 1000):
    print(f"V={V:6.1f} km/s : cout max du terme / chaleur latente locale = c x {0.25*V**2/sig**2:.4f}  (c=1,08 : {1.08*0.25*V**2/sig**2:.4f} ; c=5,2 : {5.2*0.25*V**2/sig**2:.4f})")
# echelles GL
L = U.L; print(f"L = {U.Lkpc:.2f} kpc ; Pi0*L = {PI0*L:.3e} J/m^2 ; sqrt(K_u Pi0) = {np.sqrt(KU27*PI0):.3e} J/m^2")
for k in (0.125, 0.42, 1.0):
    print(f"   k={k}: xi = L sqrt(k) = {U.Lkpc*np.sqrt(k):.0f} kpc ; Delta = hbar c / xi = {HBAR*C_LIGHT/(U.L*np.sqrt(k))/EV:.2e} eV")
x = m.x; u0 = d0['u']; du = np.diff(u0) / np.diff(x)
print(f"tension de paroi (profil D, equipartition, plane) : int u'^2 dx = {np.sum(du**2*np.diff(x)):.4f} Pi0 L ; int u'^2/2 = {0.5*np.sum(du**2*np.diff(x)):.4f}")
