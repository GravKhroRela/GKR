"""1205 (E): stability of alpha = 2 in the khronon + rotors hybrid."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

# rotor function: G(y) = 3 int_0^{1/3} D (D - sqrt(D^2+y^2)) dD = 1/27 - (1/9+y^2)^{3/2} + |y|^3
def Gp(y):  # G'(y)
    return -3*y*np.sqrt(1/9 + y*y) + 3*y*abs(y)
def Wtp(z):  # W_t'(z) = z - y*, with F'(y*) + y* = z, F' = y + G'
    if z == 0: return 0.0
    f = lambda y: 2*y + Gp(y) - z
    hi = max(1.0, 2*abs(z))
    y = brentq(f, -hi, hi, xtol=1e-15, rtol=1e-15)
    return z - y
def Wt(z):
    y = z - Wtp(z)
    F = 0.5*y*y + (1/27 - (1/9+y*y)**1.5 + abs(y)**3)
    return F + 0.5*(z-y)**2

# check expansions
for z in [1e-3, 1e-2]:
    print(f"small z={z}: Wt={Wt(z):.6e}  z^3-45/8 z^4={z**3-45/8*z**4:.6e}")
for z in [50., 200.]:
    print(f"large z={z}: Wt={Wt(z):.8f}  asym={z*z/4-z/12+13/432-1/(108*z):.8f}")

def solve_a(gN, eps, eta=1.0, arot=1.0):
    f = lambda a: eps*a + 12*eta*arot*Wtp(a/(6*arot)) - gN
    return brentq(f, 1e-12, 1e6, xtol=1e-16, rtol=1e-14)
# reproduce author's table (eps=0)
for gN in [1e-3, 1e-2, 0.1, 1, 3, 10, 100]:
    print(f"gN={gN:7g}  a_hyb={solve_a(gN, 0.0):.5f}")

print("\nQ1: relative shift of a vs eps")
for gN in [1e-3, 1e-4, 1e-5]:
    a0_ = solve_a(gN, 0.0)
    row = []
    for eps in [1e-4, 1e-3, 1e-2]:
        row.append(f"eps={eps:g}: {solve_a(gN, eps)/a0_-1:+.4f}")
    print(f"gN={gN:g}  " + "  ".join(row))
# eps<0: spontaneous field at gN=0: eps a + a^2/a_rot = 0 (deep) -> a_sp = |eps| a_rot/eta ; energy check
for eps in [-1e-4, -1e-3, -1e-2]:
    f = lambda a: eps*a + 12*Wtp(a/6)
    a_sp = brentq(f, 1e-9, 10)
    print(f"eps={eps:g}: spontaneous field a_sp/a0 = {a_sp:.4e} (|eps| = {abs(eps):g})")

print("\nQ3: Sakharov-type induced 1/G")
MPl = 1.22e19  # GeV
for N in [1, 100]:
    Lmax = MPl*np.sqrt(6*np.pi*1e-3/N)
    print(f"N={N}: eps = N L^2/(6 pi MPl^2); |eps|<=1e-3 -> L <= {Lmax:.2e} GeV")
mt = 173.0
print(f"finite part, top quark: m^2/(6 pi MPl^2) ~ {mt**2/(6*np.pi*MPl**2):.1e}")

print("\nQ4: thermal rotors, quadratic coefficient F''(0;T) = 1 - 3 int_0^{1/3} tanh(D/T) dD")
for T in [1e-4, 1e-3, 1e-2, 3e-2, 1e-1]:
    c2 = 1 - 3*quad(lambda D: np.tanh(D/T), 0, 1/3, limit=200)[0]
    print(f"T={T:g}: F''(0)={c2:.6e}   3 ln2 T = {3*np.log(2)*T:.6e}")
