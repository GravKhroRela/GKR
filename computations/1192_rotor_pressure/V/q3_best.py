"""Q3(b): most favourable normalisation (minimise max |V_c/V_law - 1| on
1-500 kpc, and separately in the transition 0.03 <= g_b/a0 <= 3), for the
point mass and Plummer models; print the profile at the optimum."""
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from core import G, A0, Baryons, solve_hydro
from q3_scan import analyse, law_mass


def best(bar, key, bracket):
    def f(lp):
        sol = solve_hydro(bar, np.exp(lp))
        return analyse(bar, sol, "")[0][key] if sol["ok"] else 1e9
    # coarse grid then bounded refinement
    grid = np.linspace(*bracket, 161)
    vals = np.array([f(x) for x in grid])
    i = int(np.argmin(vals))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    r = minimize_scalar(f, bounds=(lo, hi), method="bounded",
                        options=dict(xatol=1e-7))
    return r.x, r.fun, grid, vals


def profile(bar, lp, label):
    sol = solve_hydro(bar, np.exp(lp))
    o, rr, dev = analyse(bar, sol, label)
    print(f"  lnPt0 = {lp:.6f}: max|dV/V|[1,500] = {o['maxall']:.4f} at r = {o['r_maxall']:.2f};"
          f" transition [{o['mintr']:+.4f}, {o['maxtr_signed']:+.4f}];"
          f" deep max {o['maxdeep']:.4f}; [300,500] {o['out300']:.4f};"
          f" Mc(r_b)/Mc_law(r_b) = {o['Mc_rb']:.4f}")
    print("     r(kpc)   g_b/a0     sigma=sqrt(Theta)  Vc      Vlaw    dV/V    Mc/Mc_law")
    for r in [1, 2, 3, 5, 7, 10, 15, 20, 30, 40, 50, 70, 100, 150, 200, 300, 400, 500]:
        Vc = np.interp(r, sol["r"], sol["Vc"])
        Vl = float(bar.V_law(r))
        Mc = np.interp(r, sol["r"], sol["Mc"])
        print(f"   {r:7.1f}  {float(bar.b(r)):9.4f}  {np.sqrt(float(bar.theta(r))):10.2f}"
              f"   {Vc:7.2f}  {Vl:7.2f}  {Vc/Vl-1:+.4f}  {Mc/float(law_mass(bar, r)):8.4f}")
    return sol


if __name__ == "__main__":
    models = [("point mass", Baryons("point", 6e10), (15, 25)),
              ("Plummer a=3", Baryons("plummer", 6e10, 3.0), (None, None)),
              ("Plummer a=0.5 (compact, Q3c)", Baryons("plummer", 6e10, 0.5), (None, None))]
    for label, bar, br in models:
        bar.tabulate()
        if br[0] is None:
            # find bracket by coarse scan
            lps = np.linspace(-20, 60, 81)
            m = [analyse(bar, solve_hydro(bar, np.exp(x)), "")[0]["maxall"] for x in lps]
            j = int(np.argmin(m))
            br = (lps[max(j - 3, 0)], lps[min(j + 3, 80)])
        print(f"\n===== {label}: r_b = {bar.rb:.3f} kpc, V_f = {bar.Vf:.3f} km/s, bracket {br}")
        for key in ["maxall", "maxtr"]:
            x, fv, grid, vals = best(bar, key, br)
            print(f" optimum of {key}: lnPt0 = {x:.5f}, value = {fv:.4f}")
            profile(bar, x, label)
        sys.stdout.flush()
