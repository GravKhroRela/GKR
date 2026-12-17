"""Q2: is there a feedback with the law as fixed point?

(a) notes' model: rotors read n = b + h  -> loop gain dg/dh|_b = G_A'(n)
(b) contrast that would be required, A_req(h), for g = g*(b)    (note p.8 formula)
(c) phase criterion read as a switch: polarized iff h < p*(b); equilibria u(k)
(d) 'complementary' model E = V(x+h) - b(x+h): field independent of h
"""
from core import *

def d_fun(a):
    return 2 * a * (np.sqrt(1 + a * a) - a)

print("(a) loop gain of the notes' rotors to added charge at fixed baryons")
for R in [300, 400, 500]:
    r = r_of_kpc(R); t = target(r, UNIF)
    gain = UNIF.dGA_dn(t['n'])
    print(f"  R={R}: dg/dh|_b = G_A'(n) = {gain:.3f}  (1/(2g*) = {1/(2*t['g']):.3f});"
          f" dx/dh|_b = {gain-1:.3f}; lock requires dg/dh|_b = 0, dx/dh|_b = -1")

print("\n(b) contrast required for g = g*(b) as a function of the charge share h/p*")
for R in [300, 400, 500]:
    r = r_of_kpc(R); b = 1 / r**2; g = gstar(b); p = g - b
    row = []
    for share in [0.0, 0.05, 0.09756, 0.2, 0.5, 0.9, 1.0]:
        h = share * p; x = g - b - h
        A = x / d_fun((g + x) / 4) if x > 0 else 0.0
        fA = 2 * (1 - A) / (2 - A)
        row.append(f"h/p={share:.3f}: A={A:.6f} f={fA:.4f}")
    print(f"  R={R}: " + " | ".join(row))

print("\n(c) phase criterion as a switch (polarized iff h < p*), plateau family m = k j, R = 400 kpc")
R = 400; r = r_of_kpc(R); b = 1 / r**2; gs = gstar(b); ps = gs - b; us = np.sqrt(gs * r)
Gsw = UNIF.GA(b + ps)
print(f"  u* = {us:.6f}; at switch: g*={gs:.6f}, G_A(b+p*) = {Gsw:.6f} (ratio {Gsw/gs:.3f})")
def branches(k):
    sols = []
    # polarized: u^2/r = G_A((1 + k r u)/r^2), need h = k r u / r^2 < p*
    F = lambda u: u * u / r - UNIF.GA((1 + k * r * u) / r**2)
    us_ = np.linspace(1e-3, 20, 4001); vals = [F(u) for u in us_]
    for i in range(len(us_) - 1):
        if vals[i] * vals[i + 1] < 0:
            u = brentq(F, us_[i], us_[i + 1]); h = k * u / r
            if h < ps: sols.append(('pol', u))
    # non-polarized: u^2/r = (1 + k r u)/r^2, need h >= p*
    u = (k + np.sqrt(k * k + 4 / r)) / 2 * 1.0
    # solve u^2 = (1 + k r u)/r exactly
    u = (k + np.sqrt(k * k + 4 / r**1)) / 2 if False else (k * r + np.sqrt((k * r)**2 + 4 * r)) / (2 * r)
    if k * u / r >= ps: sols.append(('nonpol', u))
    # sliding on h = p*: m = r^2 p*, u = m/(k r), need g*(b) <= u^2/r <= G_A(b+p*)
    u = r * r * ps / (k * r); g = u * u / r
    if gs * (1 - 1e-12) <= g <= Gsw: sols.append(('slide', u, (g - gs) / (Gsw - gs)))
    return sols
for k in [0.05, 0.08, 0.1, 0.2, 0.3, 0.316, 0.35, 0.5, 0.7, 0.9, 1.0, 1.1, 1.3]:
    s = branches(k)
    txt = "; ".join(f"{x[0]} u/u*={x[1]/us:.4f}" + (f" duty={x[2]:.3f}" if len(x) > 2 else "") for x in s)
    print(f"  k={k:.3f}: {txt}")
# k giving the law in each branch
kp = brentq(lambda k: [x for x in branches(k) if x[0] == 'pol'][0][1] - us, 0.05, 0.2)
print(f"  law in polarized branch at k = {kp:.5f} (f = {UNIF.f():.5f}); in sliding/non-pol at k = r p*/u* = {r*ps/us:.5f}")
for dk in [0.06]:
    print(f"  sensitivity: k = {kp*(1+dk):.4f} (+6%) gives u/u* = {[x for x in branches(kp*(1+dk)) if x[0]=='pol'][0][1]/us:.4f};"
          f" k = 0.94*{r*ps/us:.3f} on slide gives u/u* = {[x for x in branches(0.94*r*ps/us) if x[0]=='slide'][0][1]/us:.4f}")

print("\n(d) complementary model E(x;h) = V(x+h) - b(x+h), x >= 0 (v26 common argument X = P_v + P_c)")
from scipy.optimize import minimize_scalar
for R in [300, 500]:
    r = r_of_kpc(R); b = 1 / r**2; gs = gstar(b); ps = gs - b
    out = []
    for share in [0.0, 0.1, 0.5, 0.99, 1.2]:
        h = share * ps
        res = minimize_scalar(lambda x: Vpot(min(x + h, 1 - 1e-14)) - b * (x + h),
                              bounds=(0, 1 - h - 1e-12) if h < 1 else (0, 0), method='bounded',
                              options={'xatol': 1e-16})
        x = max(res.x, 0.0)
        out.append(f"h/p*={share}: g/g*={(b+h+x)/gs:.9f}")
    print(f"  R={R}: " + " | ".join(out))
# vacuum phantom mass that a wall would have to compensate (identical in notes' model when k = f)
for Rw in [450, 600]:
    r = r_of_kpc(Rw); t = target(r, UNIF)
    print(f"  wall at {Rw} kpc: rotor/vacuum phantom mass r^2 x = {r*r*t['x']:.2f} M_b vs charge m* = {t['m']:.2f} M_b")
