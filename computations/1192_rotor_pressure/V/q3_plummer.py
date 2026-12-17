"""Q3(b,c) for cored baryons (Plummer).  Theta -> 0 at the centre
(Theta = a0 sqrt(kappa) r^{3/2}), so the 1-parameter regular family does not
exist: the self-gravity of the central charge diverges (see V_1192.md).

Variant A: Theta only, the inner singular region replaced by a central
           point mass of charge M_core (2 parameters: M_core, P at r_s).
Variant B: Theta + contact pressure P_k = K rho^2, K = 2 pi G l^2,
           l = R_k/pi (n=1 polytrope radius R_k), regular centre,
           1 parameter (central density).
Optimise max |V_c/V_law - 1| on 1-500 kpc.
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from core import G, A0, Baryons
from q3_scan import analyse, law_mass

FOURPIG = 4 * np.pi * G


def tab(bar):
    bar.tabulate(r0=1e-6, r1=1e5, n=600001)
    # d(1/Theta)/dr on the grid (finite differences in x = ln r)
    bar._dit = np.gradient(bar._it, bar._x) / np.exp(bar._x)
    return bar


def it_(bar, r):
    return np.interp(np.log(r), bar._x, bar._it)


def dit_(bar, r):
    return np.interp(np.log(r), bar._x, bar._dit)


def solve_A(bar, lnPs, Mcore, rs=0.05, r1=2000.0, n=3000):
    """Theta only, outward from rs with mu(rs) = G Mcore. Pt = 4 pi G P."""
    def rhs(x, y):
        r = np.exp(x)
        it = it_(bar, r)
        g = bar.gb(r) + y[1] / r**2
        return [-g * it * r, r**3 * np.exp(y[0]) * it]
    xs = np.linspace(np.log(rs), np.log(r1), n)
    s = solve_ivp(rhs, (xs[0], xs[-1]), [lnPs, G * Mcore], t_eval=xs,
                  method="DOP853", rtol=1e-10, atol=1e-12)
    r = np.exp(s.t)
    mu = s.y[1]
    return dict(r=r, mu=mu, Mc=mu / G, Vc=np.sqrt(r * (bar.gb(r) + mu / r**2)),
                Vlaw=bar.V_law(r), ok=s.success)


def solve_B(bar, lnrhoc, Rk=1.0, r0=1e-5, r1=2000.0, n=3000):
    """Theta + contact pressure K rho^2.  State: ln Pth (Pth = 4piG rho Theta),
    mu.  rho_t = 4 pi G rho = phi * Pth with phi = 1/Theta.
    P_tot,t = Pth + Kt rho_t^2 with Kt = K/(4 pi G) = l^2/2."""
    Kt = 0.5 * (Rk / np.pi) ** 2          # kpc^2

    def rhs(x, y):
        r = np.exp(x)
        phi, dphi = it_(bar, r), dit_(bar, r)
        Pth = np.exp(y[0])
        g = bar.gb(r) + y[1] / r**2
        # d/dr [Pth + Kt phi^2 Pth^2] = - phi Pth g
        num = -(phi * Pth * g + 2 * Kt * phi * dphi * Pth**2)
        den = 1 + 2 * Kt * phi**2 * Pth
        dPth = num / den
        return [dPth / Pth * r, r**3 * phi * Pth]
    rho_c = np.exp(lnrhoc)               # 4 pi G rho_c in (km/s/kpc)^2
    Pth0 = rho_c / it_(bar, r0)
    xs = np.linspace(np.log(r0), np.log(r1), n)
    s = solve_ivp(rhs, (xs[0], xs[-1]), [np.log(Pth0), r0**3 * rho_c / 3],
                  t_eval=xs, method="LSODA", rtol=1e-9, atol=1e-12)
    r = np.exp(s.t)
    mu = s.y[1]
    rho_t = it_(bar, r) * np.exp(s.y[0])
    return dict(r=r, mu=mu, Mc=mu / G, Vc=np.sqrt(r * (bar.gb(r) + mu / r**2)),
                Vlaw=bar.V_law(r), rho=rho_t / FOURPIG, ok=s.success)


def table(bar, sol):
    print("     r(kpc)   g_b/a0   sqrt(Theta)   Vc      Vlaw    dV/V    Mc/Mc_law")
    for r in [1, 2, 3, 5, 7, 10, 15, 20, 30, 40, 50, 70, 100, 150, 200, 300, 400, 500]:
        Vc = np.interp(r, sol["r"], sol["Vc"])
        Vl = float(bar.V_law(r))
        Mc = np.interp(r, sol["r"], sol["Mc"])
        print(f"   {r:7.1f}  {float(bar.b(r)):8.4f}  {np.sqrt(float(bar.theta(r))):9.2f}"
              f"   {Vc:7.2f}  {Vl:7.2f}  {Vc/Vl-1:+.4f}  {Mc/float(law_mass(bar, r)):8.4f}")


def summary(bar, sol, tag):
    o, rr, dev = analyse(bar, sol, "")
    print(f" {tag}: max|dV/V|[1,500] = {o['maxall']:.4f} at r = {o['r_maxall']:.1f};"
          f" transition [{o['mintr']:+.4f},{o['maxtr_signed']:+.4f}];"
          f" deep {o['maxdeep']:.4f}; [300,500] {o['out300']:.4f}")
    return o


if __name__ == "__main__":
    a = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    Mb = float(sys.argv[2]) if len(sys.argv) > 2 else 6e10
    bar = tab(Baryons("plummer", Mb, a))
    print(f"Plummer a = {a} kpc, M = {Mb:.2e}, r_b = {bar.rb:.3f}, V_f = {bar.Vf:.3f}")

    # ---------------- Variant A
    def fA(v, key="maxall"):
        s = solve_A(bar, v[0], 10 ** v[1])
        return analyse(bar, s, "")[0][key] if s["ok"] else 1e9
    best = (1e9, None)
    for lM in np.linspace(6, 11.5, 23):
        for lP in np.linspace(-10, 40, 51):
            v = fA((lP, lM))
            if v < best[0]:
                best = (v, (lP, lM))
    print("A coarse best:", best)
    res = minimize(fA, best[1], method="Nelder-Mead",
                   options=dict(xatol=1e-6, fatol=1e-7, maxiter=4000))
    print(f"A optimum: lnPt(r_s=0.05) = {res.x[0]:.4f}, M_core = {10**res.x[1]:.4e} Msun")
    sA = solve_A(bar, res.x[0], 10 ** res.x[1])
    summary(bar, sA, "A")
    table(bar, sA)
    # optimum restricted to the transition
    resT = minimize(lambda v: fA(v, "maxtr"), res.x, method="Nelder-Mead",
                    options=dict(xatol=1e-6, fatol=1e-7, maxiter=4000))
    sAT = solve_A(bar, resT.x[0], 10 ** resT.x[1])
    print(f"A optimum (transition only): M_core = {10**resT.x[1]:.4e}")
    summary(bar, sAT, "A_tr")

    # ---------------- Variant B
    for Rk in [0.5, 1.0, 2.0]:
        lr = np.linspace(-12, 12, 97)
        vals = []
        for x in lr:
            s = solve_B(bar, x, Rk)
            vals.append(analyse(bar, s, "")[0]["maxall"] if s["ok"] else 1e9)
        vals = np.array(vals)
        j = int(np.argmin(vals))
        from scipy.optimize import minimize_scalar
        rr_ = minimize_scalar(lambda x: (lambda s: analyse(bar, s, "")[0]["maxall"] if s["ok"] else 1e9)(solve_B(bar, x, Rk)),
                              bounds=(lr[max(j - 1, 0)], lr[min(j + 1, 96)]), method="bounded",
                              options=dict(xatol=1e-7))
        sB = solve_B(bar, rr_.x, Rk)
        rhoc = np.exp(rr_.x) / FOURPIG
        print(f"\nB (contact R_k = {Rk} kpc): optimum rho_c = {rhoc:.4e} Msun/kpc^3,"
              f" Mc(1 kpc) = {np.interp(1, sB['r'], sB['Mc']):.3e}")
        summary(bar, sB, f"B Rk={Rk}")
        table(bar, sB)
        sys.stdout.flush()
