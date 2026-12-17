"""Phase criterion read as a switch (polarized iff h < p*(b)); equilibria of the plateau family m = k j.
Self-contained (no globals reused)."""
from core import *

def setup(R):
    r = r_of_kpc(R); b = 1 / r**2; gs = gstar(b); ps = gs - b
    return dict(r=r, b=b, gs=gs, ps=ps, us=np.sqrt(gs * r), Gsw=UNIF.GA(b + ps))

def branches(k, S):
    r, ps, gs, Gsw = S['r'], S['ps'], S['gs'], S['Gsw']
    sols = []
    F = lambda u: u * u / r - UNIF.GA((1 + k * r * u) / r**2)
    grid = np.linspace(1e-3, 20, 4001); vals = np.array([F(u) for u in grid])
    for i in np.nonzero(vals[:-1] * vals[1:] < 0)[0]:
        u = brentq(F, grid[i], grid[i + 1])
        if k * u / r < ps: sols.append(('pol', u))
    u = (k * r + np.sqrt((k * r)**2 + 4 * r)) / (2 * r)
    if k * u / r >= ps: sols.append(('nonpol', u))
    u = r * ps / k; g = u * u / r
    if gs * (1 - 1e-12) <= g <= Gsw: sols.append(('slide', u, (g - gs) / (Gsw - gs)))
    return sols

if __name__ == '__main__':
    for R in [300, 400, 500]:
        S = setup(R)
        print(f"R={R}: u*={S['us']:.6f}, G_A(b+p*)/g* = {S['Gsw']/S['gs']:.3f}")
        for k in [0.05, 0.08, 0.1, 0.2, 0.3, 0.4, 0.42, 0.44, 0.46, 0.5, 0.7, 0.9, 0.95, 1.0, 1.1, 1.3]:
            s = branches(k, S)
            print(f"  k={k:.2f}: " + "; ".join(f"{x[0]} u/u*={x[1]/S['us']:.4f}" +
                  (f" duty={x[2]:.3f}" if len(x) > 2 else "") for x in s))
        kp = brentq(lambda k: [x for x in branches(k, S) if x[0] == 'pol'][0][1] - S['us'], 0.05, 0.2)
        ks = S['r'] * S['ps'] / S['us']
        up = [x for x in branches(kp * 1.06, S) if x[0] == 'pol'][0][1] / S['us']
        us_ = [x for x in branches(ks * 0.94, S) if x[0] == 'slide'][0][1] / S['us']
        print(f"  law: polarized branch k = {kp:.5f}; switch surface k = {ks:.5f};"
              f" +6% k (pol) -> u/u* = {up:.4f}; -6% k (slide) -> u/u* = {us_:.4f}")
