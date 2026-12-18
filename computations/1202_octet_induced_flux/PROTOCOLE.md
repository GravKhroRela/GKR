# 1202 — PROTOCOLE : quelle raideur de flux les rotors et leur mer de Dirac induisent-ils ? (calcul de κ)

Écrit le 18 décembre 2026, avant tout calcul. Accord de l'auteur (« va y ») pour calculer κ dans un petit modèle. Rappel (1201, E) : la condition u_pol''(0) = 4πG ⇔ g²/4π = Gm²/ħc ⇔ raideur de flux par lien J = κ M²/t avec d = √(π/κ) ℓ_P (si J est du second ordre en M/t). Statuts : [D], [C], [Ca], [N], [P], [I], [O].

## Remarque préalable (écrite avant tout calcul)
Un modèle à deux sites reliés par un seul lien, avec la loi de Gauss, n'a pas de raideur de flux propre : en chaîne ouverte, la loi de Gauss fixe le flux et la phase du lien s'absorbe dans la matière ; l'énergie ne dépend du flux que par un terme électrique nu (g0²/2)E², si on l'ajoute. Une raideur induite ne peut venir que de la réponse d'un milieu étendu (polarisation du vide). On remplace donc le « modèle à deux sites » par le calcul bien posé de la raideur induite par la mer de Dirac de l'octet de l'auteur, et on garde le cas à deux sites comme contrôle.

## Cadre
Octet de l'auteur (R256, note du 17 déc., p. 5 et 8) : hamiltonien à une particule de bloc h(p) = M Γ₀ + b Σ_j sin p_j Γ_j (quatre matrices de Clifford, à signes de base près), spectre E(p)² = M² + b² Σ sin² p_j, b = 2t, pas d, 2td = ħc, mer négative remplie. Couplage à un champ de jauge U(1) de lien par substitution de Peierls p → p − θ (θ phase de lien). Raideur de flux induite : coefficient de l'énergie de la mer de Dirac au second ordre dans un champ électrique statique uniforme (susceptibilité diélectrique du vide χ_vac), puis J ∝ 1/χ_vac (flux fixé par Gauss).

## Questions
- **Q1 (D)** : deux sites, un lien, loi de Gauss, sans terme électrique nu : montrer que la raideur est nulle (contrôle) ; avec un terme nu g0², qu'elle vaut g0²/2.
- **Q2 (N, Ca)** : χ_vac(M/b) de la mer de Dirac de l'octet (somme sur la zone de Brillouin, transitions de la bande négative vers la positive), pour M/b de 1e-6 à 10. Exposant effectif n de J ∝ 1/χ_vac en M/t ; comportement pour M ≪ b (logarithme attendu, à vérifier) et pour M ≫ b.
- **Q3 (Ca)** : la constante de couplage induite correspondante, g²_ind/4π ; la comparer à (m/M_P)² = 2,4e-61–2,7e-56.
- **Q4 (D, I)** : l'argument d'universalité de 1201 (Q2 : n = 2 imposé par le principe d'équivalence) vaut-il quand une seule espèce de porteurs est soutenue (principe de l'auteur : seule la charge se polarise) ? Ce qu'il exige vraiment (états internes, énergie de liaison des duos).

## Critères (fixés maintenant)
- **C1** : OUI si le contrôle Q1 est démontré.
- **C2** : donner n et χ_vac(M/b) ; dire si la mer de Dirac de l'octet induit une raideur du second ordre en M/t (OUI/NON).
- **C3** : dire si le couplage induit peut atteindre (m/M_P)² sans réglage.
- **C4** : dire si l'argument d'universalité de 1201 tient pour une seule espèce.

## V
Agent indépendant, code propre ; ne lit jamais E/.
