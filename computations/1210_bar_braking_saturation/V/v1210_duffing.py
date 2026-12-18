"""V_1210 Q4: nonlinear resonance passage of the exact charge oscillators (perp: Q=sqrt(q0^2+s^2 xi^2); par: Q=q0+s xi).
Uses resonance parameters of model A (see v1210_model_output.txt)."""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1210/V")
from v1210_model import Vp, V, Vpp, A0, GYR, M_AZ, OMB, Charge, MODELS, resonance, F2mean

out = []
P = lambda *a: out.append(" ".join(str(x) for x in a))
ch = Charge(MODELS["A_McMillan17"])

def make(kind, q0, s):
    g = Vp(q0)
    if kind == "perp":
        xmax = np.sqrt(A0**2 - q0**2) / s; xmin = -xmax
        def force(x):
            Q = np.sqrt(q0**2 + s**2 * x**2); return -s * x * Vp(Q) / Q
        def U(x):
            Q = np.sqrt(q0**2 + s**2 * x**2); return (V(Q) - V(q0)) / s
    else:
        xmax = (A0 - q0) / s; xmin = (-A0 - q0) / s
        def force(x): return -(Vp(q0 + s * x) - g)
        def U(x): return (V(q0 + s * x) - V(q0) - g * s * x) / s
    return force, U, xmin, xmax

def omega_of_E(U, E, xmin, xmax):
    # turning points
    a = brentq(lambda x: U(x) - E, 1e-12, xmax * (1 - 1e-13)) if U(xmax * (1 - 1e-13)) > E else xmax
    b = brentq(lambda x: U(x) - E, xmin * (1 - 1e-13), -1e-12) if U(xmin * (1 - 1e-13)) > E else xmin
    f = lambda x: 1 / np.sqrt(max(2 * (E - U(x)), 1e-300))
    # substitution to remove endpoint singularities: x = mid + half*sin(t)
    mid, half = (a + b) / 2, (a - b) / 2
    T = 2 * quad(lambda t: f(mid + half * np.sin(t)) * half * np.cos(t), -np.pi / 2, np.pi / 2, limit=400)[0]
    return 2 * np.pi / T

def sweep(force, U, xmin, xmax, w0, F, Wdot, direction=-1, K=None):
    """drive nu(t) = w0 + direction*(K - m Wdot t), from +K (detuning sign) through 0 to -K. returns final energy, wall flag"""
    rate = M_AZ * Wdot
    if K is None: K = max(10 * np.sqrt(rate), 12.0)
    T = 2 * K / rate
    def rhs(t, y):
        x, v, psi = y
        nu = w0 + direction * (K - rate * t)
        return [v, force(x) + F * np.cos(psi), nu]
    def wall(t, y): return min(y[0] - xmin, xmax - y[0]) - 1e-7 * (xmax - xmin)
    wall.terminal = True
    sol = solve_ivp(rhs, (0, T), [0, 0, 0], method="DOP853", rtol=1e-9, atol=1e-11, events=wall, max_step=0.05 / w0 * 2 * np.pi)
    hit = sol.status == 1
    x, v = sol.y[0], sol.y[1]
    E = 0.5 * v**2 + np.array([U(xx) for xx in x])
    n = max(len(E) // 10, 10)
    return (E[-n:].mean() if not hit else E[-1]), hit, E.max()

for kind in ["perp", "par"]:
    R = resonance(ch, kind)
    q0, s, w0, eps = R["q0"], R["s"], M_AZ * OMB, R["eps"]
    fbar = 0.8 if kind == "perp" else 8 / 15
    F_eq = np.sqrt(F2mean(R["r"], kind) / fbar)   # equatorial amplitude (one polarization)
    if kind == "perp": F_eq = F_eq  # at the equator only F_phi acts: |F|^2 = 4(Phi2/r)^2 * 1  (f_perp(0)=1)
    force, U, xmin, xmax = make(kind, q0, s)
    P(f"===== {kind}: r_res={R['r']:.2f} q0/a0={q0/A0:.3f} s={s:.0f} w0(lin)={np.sqrt(-(force(1e-6)-force(-1e-6))/2e-6):.2f} eps={eps:.4g} F_eq={F_eq:.0f}")
    P(f"  U(xmax)={U(xmax*(1-1e-12)):.4g} (=eps_wall)  U(xmin)={U(xmin*(1-1e-12)):.4g}  xmax={xmax:.3f} xmin={xmin:.3f} kpc")
    # backbone omega(E)
    P("  backbone omega(E)/omega0 :")
    Es = eps * np.array([1e-3, 1e-2, 0.03, 0.1, 0.3, 0.6, 0.9, 0.999])
    wE = [omega_of_E(U, E, xmin, xmax) for E in Es]
    for E, w in zip(Es, wE): P(f"     E/eps={E/eps:.3g}  omega/omega0={w/w0:.4f}")
    # small-amplitude kappa: omega = w0 + kappa*A^2, A = sqrt(2E)/w0
    E1 = 1e-3 * eps; kap = (wE[0] - w0) / (2 * E1 / w0**2)
    P(f"  small-amplitude kappa = {kap:.4g} (km/s/kpc)/kpc^2 -> {'STIFFENING' if kap>0 else 'SOFTENING'}")
    # Duffing jump amplitude for downward sweep (stiffening) / estimate scale
    Ac = (F_eq / (2 * w0 * abs(kap)))**(1 / 3); Ec = 0.5 * w0**2 * Ac**2
    P(f"  Duffing scale A_c=(F/(2 w0 |kappa|))^(1/3)={Ac:.3f} kpc, E_c=w0^2 A_c^2/2={Ec:.4g} = {Ec/eps:.3g} eps")
    P(f"  |Omdot| at which E_LZ(F_eq)=E_c : {np.pi*F_eq**2/(4*M_AZ*Ec)*GYR:.3g} km/s/kpc/Gyr ; =eps : {np.pi*F_eq**2/(4*M_AZ*eps)*GYR:.3g}")
    for Ffac in [1.0, 0.3, 3.0]:
        F = F_eq * Ffac
        P(f"  --- sweeps, F = {Ffac} x F_eq = {F:.0f}")
        res = []
        for direction in [-1, +1]:
            for Wg in [0.3, 1, 3, 10, 30, 100, 300]:
                W = Wg / GYR
                E, hit, Emax = sweep(force, U, xmin, xmax, w0, F, W, direction)
                ELZ = np.pi * F**2 / (4 * M_AZ * W)
                res.append((direction, Wg, E, ELZ, hit))
                P(f"     dir={'down' if direction<0 else 'up  '} |Ωdot|={Wg:6.1f}  E={E:10.4g}  E_LZ={ELZ:10.4g}  r=E/E_LZ={E/ELZ:7.3g}  E/eps={E/eps:7.3g}  Emax/eps={Emax/eps:6.3g} wall={'HIT' if hit else 'no'}")
        for direction in [-1, +1]:
            d = [(w, e, l) for (dd, w, e, l, h) in res if dd == direction and not h]
            if len(d) >= 3:
                w = np.log([x[0] for x in d]); e = np.log([x[1] for x in d]); rr = np.log([x[1] / x[2] for x in d])
                sl = np.diff(rr) / np.diff(w)
                P(f"     dir={'down' if direction<0 else 'up'}: local exponents d ln r/d ln|Ωdot| = " + ", ".join(f"{x:.2f}" for x in sl))
    P("")
txt = "\n".join(out); print(txt)
open("/home/claude/gkr/dossier_1210/V/v1210_duffing_output.txt", "w").write(txt + "\n")
