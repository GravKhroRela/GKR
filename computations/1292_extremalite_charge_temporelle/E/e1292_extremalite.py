"""1292 — La criticité est l'extrémalité de la charge temporelle (Majumdar–Papapetrou).
Métrique statique ds² = -e^{2φ}dt² + e^{2(ψ-φ)}δ ; unités gaussiennes G = 1 ; L = √-g [R - F_{μν}F^{μν}].
Avec A_0 = k e^φ = k N : coefficient total de (∂φ)² = 2(k² - 1) ; force statique sur (m, q) = (k q - m) ∇N.
Les deux s'annulent pour k = 1, q = m : ν = q²/(G m²) = 1.
"""
import sympy as sp
x, y, z, k = sp.symbols('x y z k')
phi = sp.Function('phi')(x, y, z); psi = sp.Function('psi')(x, y, z); A0 = sp.Function('A0')(x, y, z)
X3 = [x, y, z]
sqrtg = sp.exp(3*psi - 2*phi)
F2 = 2*sum(-sp.exp(-2*phi)*sp.exp(-2*(psi - phi))*sp.diff(A0, v)**2 for v in X3)
Lmax = sp.simplify(-sqrtg*F2)
grad = sum(sp.diff(phi, v)**2 for v in X3)
grav = -2*sp.exp(psi)*grad          # partie en φ de √-g R dans le repère d'Einstein (calcul 1291)
tot = sp.simplify(grav + Lmax.subs(A0, k*sp.exp(phi)).doit())
print("coefficient de (∂φ)² :", sp.factor(sp.simplify(tot/(sp.exp(psi)*grad))))
q, m = sp.symbols('q m', positive=True)
print("force statique :", sp.factor(sp.simplify(-m*sp.diff(sp.exp(phi), x) + q*sp.diff(k*sp.exp(phi), x))))
