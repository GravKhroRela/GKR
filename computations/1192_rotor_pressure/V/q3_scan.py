"""Q3(b): hydrostatic charge at sigma^2 = Theta(r) (Theta from baryons only),
in full Newtonian gravity g = g_b + G M_c(<r)/r^2.  Scan of the only free
parameter (normalisation = central pressure), comparison V_c vs V_law on
1-500 kpc.  Point mass then Plummer a = 3 kpc, M_b = 6e10 Msun.
"""
import sys
import numpy as np
from core import G, A0, Baryons, solve_hydro

np.set_printoptions(linewidth=150)


def law_mass(bar, r):
    return r**2 * A0 * bar.p(r) / G


def analyse(bar, sol, label):
    r = sol["r"]
    sel = (r >= 1) & (r <= 500)
    rr, dev = r[sel], (sol["Vc"][sel] / sol["Vlaw"][sel] - 1)
    b = bar.b(rr)
    tr = (b >= 0.03) & (b <= 3.0)        # transition: 0.03 <= g_b/a0 <= 3
    dp = (b < 0.03)                       # deep zone
    out = dict(
        maxall=np.max(np.abs(dev)), r_maxall=rr[np.argmax(np.abs(dev))],
        maxtr=np.max(np.abs(dev[tr])), r_maxtr=rr[tr][np.argmax(np.abs(dev[tr]))],
        mintr=dev[tr].min(), maxtr_signed=dev[tr].max(),
        maxdeep=np.max(np.abs(dev[dp])),
        out300=np.max(np.abs(dev[rr >= 300])),
        Mc_rb=np.interp(bar.rb, r, sol["Mc"]) / law_mass(bar, bar.rb),
        Mc_500=np.interp(500, r, sol["Mc"]),
    )
    return out, rr, dev


def scan(bar, lnP0s, label):
    print(f"\n=== {label}: r_b = {bar.rb:.3f} kpc, V_f = {bar.Vf:.3f} km/s ===")
    print(" lnPt0   Mc(r_b)/Mc_law  max|dV/V|[1,500] (at r)  transition [min,max]"
          "  max|.|deep  max|.|[300,500]  Mc(500)/Msun")
    res = []
    for lp in lnP0s:
        sol = solve_hydro(bar, np.exp(lp))
        if not sol["ok"]:
            print(f" {lp:6.2f}  integration failed")
            continue
        o, rr, dev = analyse(bar, sol, label)
        res.append((lp, o))
        print(f" {lp:6.2f}  {o['Mc_rb']:10.4f}   {o['maxall']:.4f} ({o['r_maxall']:7.2f})"
              f"   [{o['mintr']:+.4f},{o['maxtr_signed']:+.4f}]   {o['maxdeep']:.4f}"
              f"   {o['out300']:.4f}   {o['Mc_500']:.3e}")
        sys.stdout.flush()
    return res


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "point"
    if which == "point":
        bar = Baryons("point", 6e10)
    else:
        bar = Baryons("plummer", 6e10, float(sys.argv[2]) if len(sys.argv) > 2 else 3.0)
    lo, hi, n = (float(x) for x in sys.argv[3:6]) if len(sys.argv) > 5 else (0, 40, 41)
    scan(bar, np.linspace(lo, hi, int(n)), which)
