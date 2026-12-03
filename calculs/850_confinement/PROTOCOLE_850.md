# PROTOCOLE 850 — Confiner le domaine souple au splashback : quelles formes d'action ? (écrit avant calcul, 2 déc. 2026)

Étude des formes possibles. Aucune n'est adoptée : la modification de l'action relève de l'auteur.

## Bilan local (traité v0.63)
Densités d'énergie d'un point, en Pa, comparées entre phase figée et phase souple.
- **Moteur de volume** de la phase souple : A_pol |G_2L(y)|, avec y le champ réduit de la loi. Il est positif pour tout y > 0 : la phase souple est toujours plus basse.
- **Pression de courbure de paroi** : 2Υ/r, avec Υ = 5,96e5 J/m². Elle s'oppose à l'avancée.
- **Énergie multi-flots du condensat** : E_ms = (κ/2) ρ_c ⟨|Δu|²⟩, avec κ = 10.
  - ⟨|Δu|²⟩ = 3σ²(r) dans la région multi-flux (r < R_sp), σ donné par Jeans isotrope sur un NFW de Dutton–Macciò.
  - ⟨|Δu|²⟩ ≈ 0 au-delà (flux unique).
- **Hauteur de barrière** déjà présente : W_0,p = 3,6e-14 Pa.

## Formes testées
- **F0, action actuelle.** E_ms pèse sur la phase souple (χ_lock = λ³). Le domaine avance tant que A_pol|G_2L| − E_ms > 2Υ/r.
- **F1, ressort déplacé dans la phase figée** (χ_lock = (1 − λ)³). E_ms pèse sur la phase figée. Le domaine avance tant que A_pol|G_2L| + E_ms > 2Υ/r.
- **F2, F1 plus un coût de volume de la phase souple** ε_b = W_0,p, constante existante, non ajustée. Le domaine avance tant que A_pol|G_2L| + E_ms − ε_b > 2Υ/r.
- **F2-témoins.** ε_b = W_0,p/3 et 3 W_0,p, pour mesurer la sensibilité, avec statut indicatif.

## Critères (fixés avant calcul)
Pour M200 = 1e10, 1e11, 1e12 et 1e13 M☉ à z = 0 :
- **(a)** bord du domaine r_e dans [0,7 ; 1,3] R_sp ;
- **(b)** région des courbes de rotation (r ≤ 0,15 R200) souple.

Verdicts :
- **CONFINE-OUI** pour une forme si (a) et (b) sont remplis pour les quatre masses, sans réglage.
- **CONFINE-PARTIEL** si (a) est rempli pour au moins deux masses.
- **CONFINE-NON** sinon.

Information :
- les amas (1e14–1e15 M☉) sont multi-flux, donc souples par F1/F2, sauf clause de dégénérescence ;
- conséquences pour le ressort κ (NGC 2419, naines de marée).

V recalcule σ(r), E_ms et les bords indépendamment, sans lire E.
