"""1296 — Confinement du graviphoton et du module par l'ordre des domaines.
Couplage diélectrique : -(e^{-2aσ}/16π χ) F² - (1/8πG χ)(∂σ)². Graviphoton ∝ q² χ_A, module ∝ a² G m² χ_σ.
"""
import sympy as sp
G,m,a,cA,cS,k,Om=sp.symbols('G m a chi_A chi_sigma chi Omega',positive=True)
F=sp.expand(-G*m**2-a**2*G*m**2*cS+(1+a**2)*G*m**2*cA)
print("F_cc =",sp.factor(F),"; χ_A=χ_σ=χ :",sp.factor(F.subs({cA:k,cS:k})))
print("d ln m/d ln a = -a² Ω χ_fond ; KK, Ω=0,84 :",-3*0.84,"× χ_fond ; borne 1e-2 ⇒ χ_fond <",1e-2/(3*0.84))
