"""1293 — (1) Le terme khronométrique α a² est le terme de Maxwell de la normale de l'horloge : F(n)² = -2 a².
(2) Le secteur extrémal statique est une direction nulle pour tout couplage de dilaton a (Maxwell a=0, Kaluza–Klein a=√3).
"""
import sympy as sp
t, x, y, z, a = sp.symbols('t x y z a', real=True)
X = [t, x, y, z]
N = sp.Function('N')(t, x, y, z)
g1, g2, g3 = [sp.Function(f'g{i}')(t, x, y, z) for i in (1, 2, 3)]
g = sp.diag(-N**2, g1, g2, g3); gi = g.inv()
n = [-N, 0, 0, 0]
F = sp.Matrix(4, 4, lambda m, k: sp.diff(n[k], X[m]) - sp.diff(n[m], X[k]))
F2 = sp.simplify(sum(gi[m, p]*gi[k, q]*F[m, k]*F[p, q] for m in range(4) for k in range(4) for p in range(4) for q in range(4)))
a2 = sp.simplify(sum(gi[i, i]*sp.diff(sp.log(N), X[i])**2 for i in (1, 2, 3)))
print("(1) F(n)² + 2a² =", sp.simplify(F2 + 2*a2))
H = sp.Function('H')(x, y, z); X3 = [x, y, z]
phi = -sp.log(H)/(1 + a**2); sig = -a*sp.log(H)/(1 + a**2); A0 = 1/(sp.sqrt(1 + a**2)*H)
d2 = lambda f: sum(sp.diff(f, v)**2 for v in X3)
L = -2*d2(phi) - 2*d2(sig) + 2*sp.exp(-2*a*sig - 2*phi)*d2(A0)
print("(2) lagrangien statique sur l'ansatz extrémal :", sp.simplify(L), "| a=√3 :", sp.simplify(L.subs(a, sp.sqrt(3))))
