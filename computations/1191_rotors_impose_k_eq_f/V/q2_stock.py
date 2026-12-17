"""Charge mass needed on the h = p branch (charge carries the whole supplement, k = f = 1)
versus the A = 18/19 branch, and exhaustion radius for the R224 stock M_tot <= 8.2604 M_b."""
from core import *
M_TOT = 8.2604
mph = lambda r: r * r * (gstar(1 / r**2) - 1 / r**2)
for R in [100, 300, 400, 500]:
    r = r_of_kpc(R)
    print(f"R={R}: phantom mass r^2 p* = {mph(r):.3f} M_b ; A=18/19 charge m* = {target(r, UNIF)['m']:.3f} M_b")
rx = brentq(lambda r: mph(r) - (M_TOT - 1), 1, 50)
print(f"h = p branch exhausts the stock {M_TOT-1:.4f} M_b of charge at r = {rx:.3f} -> R = {rx*RB_KPC:.1f} kpc")
