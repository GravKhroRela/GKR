"""1294 — Lecture de Kaluza–Klein : dilaton actif dans le fond cosmique.
□σ = 4πG a ρ_c (L = (R - 2(∂σ)²)/16πG - m(σ) n, m ∝ e^{aσ}) ; ère de matière H = 2/3t.
Résultat : d ln m / d ln a = -a² Ω_c ; Kaluza–Klein (a² = 3, Ω_c = 0,84) : -2,5.
"""
import sympy as sp
t, a, Om, k = sp.symbols('t a Omega k', positive=True)
H = 2/(3*t); sig = -k*sp.log(t)
ksol = sp.solve(sp.simplify(sp.diff(sig, t, 2) + 3*H*sp.diff(sig, t) + sp.Rational(3, 2)*a*Om*H**2), k)[0]
lna = sp.symbols('lna')
d = sp.diff((-ksol*sp.log(t)).subs(t, sp.exp(sp.Rational(3, 2)*lna)), lna)
print("d ln m / d ln a =", sp.simplify(a*d), "; KK :", float((a**2*Om).subs({a: sp.sqrt(3), Om: 0.84})))
