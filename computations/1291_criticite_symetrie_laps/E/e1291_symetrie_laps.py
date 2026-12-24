"""1291 — La criticité comme symétrie du laps statique.
Vérifie symboliquement, pour ds² = -e^{2φ}dt² + e^{-2φ} γ̃, γ̃ = e^{2ψ}δ :
  (1) √-g R - √γ̃ [R̃ - 2 (∂̃φ)²] est une divergence (équations d'Euler–Lagrange nulles) ;
  (2) N√γ a_i a^i = √γ̃ (∂̃φ)², a_i = ∂_i ln N ;
  (3) à α = 2, l'action statique √γ̃[R̃ - (2-α)(∂̃φ)²] ne dépend plus de φ.
"""
import sympy as sp
from sympy.calculus.euler import euler_equations
t, x, y, z, al = sp.symbols('t x y z alpha')
phi = sp.Function('phi')(x, y, z); psi = sp.Function('psi')(x, y, z)
def chris(g, gi, X):
    n = len(X)
    return [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(n))/2)
              for c in range(n)] for b in range(n)] for a in range(n)]
def ricci(g, X):
    gi = g.inv(); n = len(X); G = chris(g, gi, X); R = 0
    for b in range(n):
        for c in range(n):
            R += gi[b, c]*sum(sp.diff(G[a][b][c], X[a]) - sp.diff(G[a][b][a], X[c])
                              + sum(G[a][a][d]*G[d][b][c] - G[a][c][d]*G[d][b][a] for d in range(n)) for a in range(n))
    return sp.simplify(R)
X4 = [t, x, y, z]; X3 = [x, y, z]
g4 = sp.diag(-sp.exp(2*phi), *[sp.exp(2*(psi - phi))]*3)
LEH = sp.exp(phi)*sp.exp(3*(psi - phi))*ricci(g4, X4)
gt = sp.diag(*[sp.exp(2*psi)]*3)
grad2 = sum(sp.exp(-2*psi)*sp.diff(phi, v)**2 for v in X3)
Lred = sp.exp(3*psi)*(ricci(gt, X3) - 2*grad2)
print("(1) Euler–Lagrange de la différence :", [sp.simplify(e.lhs) for e in euler_equations(sp.expand(LEH - Lred), [phi, psi], X3)])
Lkh = sp.exp(phi)*sp.exp(3*(psi - phi))*sum(sp.exp(-2*(psi - phi))*sp.diff(phi, v)**2 for v in X3)
print("(2) N√γ a² - √γ̃(∂̃φ)² =", sp.simplify(Lkh - sp.exp(3*psi)*grad2))
Ltot = Lred + al*sp.exp(3*psi)*grad2
print("(3) dépendance en φ à α=2 :", [sp.simplify(sp.diff(Ltot.subs(al, 2), sp.diff(phi, v))) for v in X3], sp.simplify(sp.diff(Ltot.subs(al, 2), phi)))
