"""1204 (E): support as a metric mode. Static weak-field GR (+ khronometric alpha term).

Energy per Fourier mode k (static, Newtonian gauge):
  E_k = kap*[2 phi psi - psi^2 - (alpha/2) phi^2] + S phi + T psi,  kap = k^2/(8 pi G)
  S = energy-density source (rho_b + a rho_c), T = 3p source (b rho_c).
"""
import sympy as sp

phi, psi, kap, S, T, al, G, k = sp.symbols('phi psi kappa S T alpha G k', real=True)
a, b, rb, rc = sp.symbols('a b rho_b rho_c', real=True)

E = kap*(2*phi*psi - psi**2 - al/2*phi**2) + S*phi + T*psi
sol = sp.solve([sp.diff(E, phi), sp.diff(E, psi)], [phi, psi], dict=True)[0]
Eon = sp.simplify(E.subs(sol))
print("phi* =", sp.simplify(sol[phi]), "  psi* =", sp.simplify(sol[psi]))
print("E_on =", sp.factor(Eon))

# Q1 identity (alpha = 0): E_on = -kap*phi^2 + kap*(phi-psi)^2  (times k^2 -> gradients)
ident = sp.simplify((Eon - (-kap*sol[phi]**2 + kap*(sol[phi]-sol[psi])**2)).subs(al, 0))
print("Q1 identity residual (alpha=0):", ident)

# Q2: two species
Etwo = sp.expand(Eon.subs({S: rb + a*rc, T: b*rc}).subs(kap, k**2/(8*sp.pi*G)))
newt = -2*sp.pi*G/k**2          # Newtonian self-energy factor per rho^2 with G
GN = sp.simplify(sp.Poly(Etwo, rb, rc).coeff_monomial(rb**2) / newt * G)
cross = sp.simplify(sp.Poly(Etwo, rb, rc).coeff_monomial(rb*rc) / (2*newt*GN/G))
self_c = sp.simplify(sp.Poly(Etwo, rb, rc).coeff_monomial(rc**2) / (newt*GN/G))
print("G_N =", GN)
print("cross coefficient (unit = normal) :", sp.factor(cross))
print("charge self-energy coefficient delta :", sp.factor(self_c))
print("solutions (alpha=0):", sp.solve([cross-1, self_c.subs(al, 0)], [a, b], dict=True))
bsol = sp.solve(self_c.subs(a, 1-b), b)
print("with a+b=1, delta=0 -> b =", [sp.simplify(x) for x in bsol])

# Q3: inertia (rho+p) / active (rho+3p) ; lensing (phi+psi)/(2 phi) for the charge alone
inertia = (a + b/3)          # rho_c*(a) energy + p = b rho_c/3
active = a + b
print("inertia/active at a+b=1 :", sp.simplify((inertia/active).subs(a, 1-b)))
phc = sol[phi].subs({S: a*rc, T: b*rc}); psc = sol[psi].subs({S: a*rc, T: b*rc})
lens = sp.simplify(((phc+psc)/(2*phc)).subs(a, 1-b))
print("lensing/dynamical mass of charge (a+b=1):", sp.factor(lens))
bs = sp.sqrt(2/(2-al))
print("at delta=0: b =", bs, " inertia/active =", sp.simplify(1-2*bs/3),
      " lensing ratio =", sp.simplify(lens.subs(b, bs)))
for av in [0, sp.Rational(1, 10), 1, sp.Rational(19, 10), sp.Rational(199, 100)]:
    print(f"  alpha={float(av):5.2f}  G_N/G={float(2/(2-av)):8.3f}  b={float(bs.subs(al,av)):.4f}"
          f"  inertia/active={float((1-2*bs/3).subs(al,av)):+.4f}  lensing={float(lens.subs(b,bs).subs(al,av)):.4f}")
