"""V1255 - Q1 (thermal part) and the author's decision m c^2 = 1 eV.
(1) cold limit of the Legendre construction; (2) Theta_99 (eq. 20.2); (3) common temperature from the formation budget
with a frozen cold D profile (first order: (3/2) int P_B + int rho_n Dmu + layer energy = budget);
(4) entropy gain from the curvature identity (eq. 23.2)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from scipy.optimize import brentq
from lib1255 import *
from lib_thermal import *
from lib_dipole import Profile

H = 2 * np.pi * HBAR
print('--- (1) cold limit: v_0 from Legendre vs closed form')
for w in (0.001, 0.0063, 0.047, 0.3):
    vT, v0, eR, vpT, vp0 = v_Th(w, 0.0)
    print(f'  w={w}: v0={v0:.12e} closed={v(w):.12e}  v0\'={vp0:.10e} closed={vp(w):.10e}')

print('--- (2) Theta_99')
yb = 4e-5
q0 = w_law(yb)[0]
print(f'  q0/a0 at g_b/a0=4e-5: {q0:.12f} (note 0.006309565215)')
ws = 0.99 * q0; ys = (yb + 2 * ws) / 12
Th99 = brentq(lambda T: 6 * D_Th(ys, T) - ws, 1e-8, 1e-5, xtol=1e-16)
print(f'  Theta_99 = {Th99:.9e} (note 2.62455166e-7)')
# ratio q_Theta/q_0 at Theta = 3e-7 : solve 12(y - D) = yb with w=6D
def qratio(Th):
    y = brentq(lambda y: 12 * (y - D_Th(y, Th)) - yb, 1e-8, 0.1, xtol=1e-18)
    return 6 * D_Th(y, Th) / q0
print(f'  q_Theta/q_0 at Theta=3e-7: {qratio(3e-7):.7f} (note 0.9873194)')
print(f'  chi_R(Theta=2.442e-7) = {chiR(2.442e-7):.6f}; 1-chi_R vs 3 sqrt(Th) int(1-tanh z^2): ', end='')
from scipy.integrate import quad
I = quad(lambda z: 1 - np.tanh(z * z), 0, np.inf)[0]
print(f'{1-chiR(2.442e-7):.5e} vs {3*np.sqrt(2.442e-7)*I:.5e}')
print(f'  E_c >= m s_T^2/Theta_99 for m c^2=10 meV, s_T=200 km/s: {0.010*(200e3/C_LIGHT)**2/Th99*1e3:.3f} meV (note 16.96)')

print('--- (3) common temperature on the frozen cold D profile')
d = np.load('prof_D.npz'); m = Model('D', x=d['x']); U = m.U
u, M, Mtot = d['u'], d['M'], float(d['Mtot'])
Pr = Profile(m, u, M, Mtot)
S = Solver(m, Mtot)
mu = S.mu_profile(u, M)       # per cell
conv = U.Eu * G / (A0 * U.L**2)
ic = Pr.ic
dmu = np.maximum((mu - mu[ic - 5]) * conv, 0.0)      # J/kg, per cell
dmu[:ic] = 0.0
rc = m.xm * U.L                                        # m
Vc = 4 * np.pi * m.Vc * U.L**3                         # m^3 (cells)
eD = m.energy(u, M)
# cloud energy (same code path as v1_checks)
from scipy.integrate import quad as q1
xi_ = 500 / U.Lkpc; X = m.x[-1]; mt = Mtot
bcl = 3 * mt * U.A / xi_**3
wcl = lambda x: mt * min(x / xi_, 1)**3 / x**2
ecl = q1(lambda x: x**2 * bcl * U.phi(x), 0, xi_, limit=200)[0] + q1(lambda x: -x**2 * U.B * wcl(x)**2 / 2, 0, xi_, limit=200)[0] \
      + q1(lambda x: -x**2 * U.B * wcl(x)**2 / 2, xi_, X, limit=200)[0]
budget = (ecl - eD) * U.Eu
print(f'  e_cloud={ecl:.6f} e_D={eD:.6f} budget = {ecl-eD:.6f} E_u (note 0.011405) = {budget:.4e} J')
# layer energy table vs w at given Theta: e_R(w) per a0^2/C
lam = Pr.lam; wn = Pr.w
Mc_kg = U.msun(Mtot) * MSUN
Ev_layers_cache = {}
def layer_energy(Th):
    if Th in Ev_layers_cache: return Ev_layers_cache[Th]
    wg = np.geomspace(1e-5, 0.6, 40)
    eRg = np.array([v_Th(wi, Th)[2] for wi in wg])
    # w=0 limit: v_Th(0) = 72 (G_Th(0)-G_0(0)), energy at w->0
    g0, g0T = dG(0.0, Th)
    eR0 = 72 * (g0 - Th * g0T)
    wq = np.clip(wn, 0, 0.6)
    eRn = np.interp(np.log(np.maximum(wq, 1e-5)), np.log(wg), eRg)
    eRn = np.where(wq < 1e-5, eR0, eRn)
    E = U.B * np.sum(m.Vn * lam * eRn) * U.Eu    # J
    Ev_layers_cache[Th] = E
    return E
def bose(T, mev):
    mk = mev * 1e-3 * EV / C_LIGHT**2
    kT = KB * T
    Lam = H / np.sqrt(2 * np.pi * mk * kT)
    s2 = kT / mk
    x = dmu / s2
    nL3 = polylog_exp(1.5, x); pL3 = polylog_exp(2.5, x)
    rho_n = mk / Lam**3 * nL3
    P_B = kT / Lam**3 * pL3
    Mn = np.sum(rho_n * Vc)
    Eth = 1.5 * np.sum(P_B * Vc)
    Epot = np.sum(rho_n * dmu * Vc)
    return dict(Mn=Mn, Eth=Eth, Epot=Epot, s=np.sqrt(s2), fug_edge=np.exp(-x[-1]), Lam=Lam, rho_n=rho_n)
rows = []
for mev, Ec in ((10, 0.017), (10, 1.0), (1000, 1.0), (1000, 0.017), (1000, 3.0)):
    def resid(lnT):
        T = np.exp(lnT); b = bose(T, mev)
        Th = KB * T / (Ec * EV)
        return b['Eth'] + b['Epot'] + layer_energy(Th) - budget
    lnT = brentq(resid, np.log(1e-6), np.log(1.0), xtol=1e-10)
    T = np.exp(lnT); b = bose(T, mev); Th = KB * T / (Ec * EV)
    EL = layer_energy(Th)
    qr = qratio(Th)
    # thermal correction of R at fixed profile (note 19.x): (2B/N) int x w lam' [v_Th'-v'] xi^2
    from lib_dipole import xi_note
    xx = np.linspace(0.52, 5, 3000)
    lp = lam_of_u(Pr.us(xx))[1] * Pr.us(xx, 1); ww = Pr.wfield(xx); ll = lam_of_u(Pr.us(xx))[0]
    wgr = np.geomspace(1e-4, 0.05, 25)
    dvp = np.array([v_Th(wi, Th)[3] - v_Th(wi, Th)[4] for wi in wgr])
    dv = np.interp(np.log(ww), np.log(wgr), dvp)
    A_ = Pr.R_analytic()
    dR = 2 * U.B / A_['N'] * np.trapezoid(xx * ww * lp * dv * xi_note(xx)**2, xx)
    TdS = -U.Eu * A_['N'] * (A_['R'] + dR) * 1e-6 / 6
    print(f'  m c^2={mev/1000:g} eV, E_c={Ec:g} eV: T={T*1e3:.4f} mK  s_T={b["s"]/1e3:.1f} km/s  Theta={Th:.4e}'
          f'  normal fraction={b["Mn"]/Mc_kg:.3e}  fugacity(box)={b["fug_edge"]:.4f}'
          f'  E: gas {b["Eth"]/budget:.3f} pot {b["Epot"]/budget:.3f} layers {EL/budget:.3f}'
          f'  q_Th/q_0(deep)={100*qr:.2f}%  dR_th={dR:+.2e}  T dS(eps=1e-3)={TdS:.3e} J  dS/kB={TdS/(KB*T):.3e}', flush=True)
    # where is the normal mass?
    cm = np.cumsum(b['rho_n'] * Vc) / b['Mn']
    print(f'      normal mass half-radius {np.interp(0.5, cm, rc/KPC):.0f} kpc, 90%: {np.interp(0.9, cm, rc/KPC):.0f} kpc ;'
          f' E_c needed for Theta<=Theta_99 at this T: {KB*T/Th99/EV:.3f} eV')
