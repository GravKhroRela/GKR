"""Dossier 1144 / V, point G: Affleck-Dine abundance for
V = 1/2 (m^2 - c_H H^2)|Psi|^2 + |Psi|^(2d-2)/M^(2d-6) + (A m Psi^d/(d M^(d-3)) + h.c.)   (article: d = 6),
kinetic term 1/2 |dPsi|^2 (same normalisation as the mass term), radiation domination H = 1/(2t).
Rescaling Psi = Psi_* psi, Psi_* = (m M^(d-3))^(1/(d-2)), tau = m t, h = H/m = 1/(2 tau):
  psi'' + 3 h psi' + (1 - c_H h^2) psi + 2(d-1)|psi|^(2d-4) psi + 2 A* conj(psi)^(d-1) = 0.
Comoving quanta number N_q = tau^(3/2) (|psi'|^2 + |psi|^2)/2 (late), charge N_c = tau^(3/2) Im(conj(psi) psi').
n/s = 2^(3/2) N_q m Psi_*^2 / [ (2 pi^2/45) g_s (90/(pi^2 g))^(3/4) (m M_Pr)^(3/2) ]."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MPR = 2.435e18          # GeV, reduced Planck mass
GS = G = 106.75
KS = (2 * np.pi**2 / 45) * GS * (90 / (np.pi**2 * G))**0.75
RHO_OVER_S = 0.437e-9   # GeV: Omega_c h^2 = 0.12 -> rho_c/s_0

def run(d=6, cH=1.0, A=1.0, theta0=np.pi / (2 * 6) * 0.5, tau0=0.02, tau1=300.0):
    def rhs(t, y):
        p = y[0] + 1j * y[1]; dp = y[2] + 1j * y[3]
        h = 1 / (2 * t)
        dd = -3 * h * dp - (1 - cH * h * h) * p - 2 * (d - 1) * abs(p)**(2 * d - 4) * p - 2 * np.conj(A) * np.conj(p)**(d - 1)
        return [dp.real, dp.imag, dd.real, dd.imag]
    h0 = 1 / (2 * tau0)
    r0 = ((cH * h0**2 - 1) / (2 * (d - 1)))**(1 / (2 * d - 4))       # Hubble-induced minimum (A-term neglected)
    # slow-roll tracking velocity: r ~ tau^(-1/(d-2))  ->  r' = -r/((d-2) tau)
    p0 = r0 * np.exp(1j * theta0); dp0 = -p0 / ((d - 2) * tau0)
    sol = solve_ivp(rhs, (tau0, tau1), [p0.real, p0.imag, dp0.real, dp0.imag], method="DOP853", rtol=1e-10, atol=1e-13, dense_output=True)
    tt = np.linspace(0.8 * tau1, tau1, 4000)
    y = sol.sol(tt); p = y[0] + 1j * y[1]; dp = y[2] + 1j * y[3]
    Nq = np.mean(tt**1.5 * 0.5 * (abs(dp)**2 + abs(p)**2))
    Nc = np.mean(tt**1.5 * np.imag(np.conj(p) * dp))
    return Nq, Nc

def n_over_s(m_GeV, M_GeV, Nq, d=6):
    Pst2 = (m_GeV * M_GeV**(d - 3))**(2 / (d - 2))
    return 2**1.5 * Nq * m_GeV * Pst2 / (KS * (m_GeV * MPR)**1.5)

def M_needed(m_eV, Nq, d=6):
    m = m_eV * 1e-9
    target = RHO_OVER_S / m
    f = lambda lM: np.log(n_over_s(m, 10**lM, Nq, d) / target)
    return 10**brentq(f, -10, 60)

if __name__ == "__main__":
    print(f"entropy constant K_s = {KS:.3f}; n/s = {2**1.5/KS:.4f} N_q (M/M_Pr)^(3/2) for d = 6 (m-independent)")
    print("check rho_c/s0: 1.0537e-5*0.12/2891.2 GeV =", 1.0537e-5 * 0.12 / 2891.2)
    m1 = 1e-9
    for g in (106.75,):
        Tosc = np.sqrt((m1 / 3) * MPR / np.sqrt(np.pi**2 * g / 90))
        print(f"T_osc(3H=m, m=1 eV, g*={g}) = {Tosc/1e3:.1f} TeV")
    print("\n d   c_H   A    theta0   N_q      N_c/N_q   M_UV/M_Pr at m = 1, 1.2e-2, 6e-3 eV")
    res = {}
    for d in (6, 7, 8, 5, 4):
        for cH in (0.5, 1.0, 3.0):
            for th in (np.pi / (4 * d), np.pi / (2 * d) * 0.9):
                Nq, Nc = run(d=d, cH=cH, theta0=th)
                Ms = [M_needed(me, Nq, d) / MPR for me in (1.0, 1.2e-2, 6e-3)]
                res[(d, cH, round(th, 3))] = (Nq, Nc, Ms)
                print(f" {d}  {cH:4.1f}  1.0  {th:6.3f}  {Nq:8.4f}  {Nc/Nq:+7.3f}   " + "  ".join(f"{x:9.3g}" for x in Ms))
    # scaling exponents (analytic): n/s ∝ m^((6-d)/(2(d-2))) M^(2(d-3)/(d-2)) ; required n/s ∝ 1/m
    print("\nAnalytic: n/s ∝ m^[(6-d)/(2(d-2))] (M/M_Pr)^[2(d-3)/(d-2)];  required M ∝ m^[-(d+2)/(4(d-3))]")
    for d in (4, 5, 6, 7, 8, 10):
        print(f"  d={d}: n/s ∝ m^{(6-d)/(2*(d-2)):+.3f} M^{2*(d-3)/(d-2):.3f};  M_req ∝ m^{-(d+2)/(4*(d-3)):.3f}")
    # rho_Psi / rho_rad at T_osc
    for me in (1.0, 1.2e-2, 6e-3):
        Tosc = np.sqrt((me * 1e-9 / 3) * MPR / np.sqrt(np.pi**2 * G / 90))
        print(f"m = {me:g} eV: T_osc = {Tosc/1e3:.2f} TeV, rho_Psi/rho_rad(T_osc) = (4/3)(0.437 eV)/T_osc = {(4/3)*0.437e-9/Tosc:.1e}")
