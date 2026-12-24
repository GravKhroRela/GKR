"""1295 — Graviphoton de Scherk et module : forces statiques, raideur critique, résidu de l'horloge.
Échange statique linéarisé : -G m1 m2 (graviton) - G D1 D2 (module, D = a m pour la charge, 0 pour un baryon) + q1 q2 (graviphoton).
"""
import sympy as sp
G,m,M,q,a,al,P=sp.symbols('G m M q a alpha P',positive=True)
F=lambda s1,s2: sp.simplify(-G*s1[0]*s2[0]-G*s1[1]*s2[1]+s1[2]*s2[2])
qbps=sp.solve(F((m,a*m,q),(m,a*m,q)),q)[0]
print("q_BPS =",qbps,"; Kaluza–Klein (a=√3) :",sp.simplify(qbps.subs(a,sp.sqrt(3))))
c=(m,sp.sqrt(3)*m,2*sp.sqrt(G)*m); b=(M,0,0)
print("charge–charge",F(c,c),"| charge–baryon",F(c,b),"| baryon–baryon",F(b,b))
E=-4*sp.pi*sp.sqrt(G)*P; print("K_P =",sp.simplify(2*(E**2/(8*sp.pi))/P**2))
GN=G/(1-al/2); print("ε_G =",sp.series(sp.simplify((-GN+G)/GN),al,0,2).removeO())
