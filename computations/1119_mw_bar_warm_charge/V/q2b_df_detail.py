#!/usr/bin/env python3
"""1119 V -- Q2b: detail of the ergodic DF f(E) (sign, where) for law / Eilers-based / NFW densities;
smoothness check of the law density far out."""
import pickle, numpy as np
import mw1119 as M, eddington1119 as ED
L = []
def P(s=""):
    print(s); L.append(s)
st = pickle.load(open("q2_store.pkl", "rb"))
def edd(r, rho, g, rt=500.0):
    rr = np.concatenate([r, np.geomspace(r[-1] * 1.01, 2e4, 400)])
    gg = np.concatenate([g, g[-1] * (r[-1] / rr[len(r):]) ** 2])
    rh = np.concatenate([rho, rho[-1] * (r[-1] / rr[len(r):]) ** 2]) * np.exp(-(rr / rt) ** 2)
    return ED.eddington(rr, rh, ED.psi_of(rr, gg, tail=gg[-1] * rr[-1]), nE=800)
for key in [("McM17", "law"), ("McM17", "lawscaled"), ("McM17", "eilers"), ("McM17", "nfw"), ("disc+20%", "law"), ("disc-20%", "law")]:
    r, rho, Vc2, sA, sB, gA, gB, Mc = st[key]
    E, f, rE = edd(r, rho, gB)
    P(f"== {key}: f(E) [arb. units Msun kpc^-3 (km/s)^-3] vs r(E) (radius where Psi = E)")
    for x in [0.05, 0.2, 0.5, 1, 2, 3, 4, 4.5, 5, 5.5, 6, 6.6, 8, 10, 15, 20, 25, 30, 40, 60, 80, 100]:
        P(f"   r(E)={x:6.2f}  f={np.interp(x, rE[::-1], f[::-1]):+.4e}")
    m = (rE > 0.02) & (rE < 100); neg = m & (f < 0)
    P(f"   negative: {neg.sum()} of {m.sum()};  min f / f(r=30) = {f[m].min():.3e} / {np.interp(30, rE[::-1], f[::-1]):.3e}")
    s = np.gradient(np.log(rho), np.log(r))
    P("   d ln rho/d ln r at 20,25,30,35,40,60,80,100: " + ", ".join(f"{np.interp(x, r, s):+.2f}" for x in (20, 25, 30, 35, 40, 60, 80, 100)))
open("out_q2b_df.txt", "w").write("\n".join(L) + "\n")
