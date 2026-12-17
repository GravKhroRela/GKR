# 1199 — BILAN : l'horloge du duo

17 décembre 2026. E : E/ANALYTIQUE.md, e1199.py, e1199_runs.py. V : V/V_1199.md (code indépendant, n'a pas lu E ; n'avait pas accès aux dossiers 1074, 1170, 1187, 1188). Idée de l'auteur : les six rotors seraient un duo de charges temporelles d'environ 1 eV ; « si c'est la charge temporelle, l'horloge est-elle dans le rotor ? ».

## Correction préalable (V, vérifiée dans l'article)
**Le protocole se trompait sur la nature de la charge.** Dans la v26.2, la charge est le nombre de bosons de Ψ, c'est-à-dire la charge de Noether de Ψ → e^{iθ}Ψ (l. 74, 92). Le décalage de l'horloge T donne une autre quantité conservée, la charge d'horloge C_T = a³γR²(Q_T − Ω) (l. 627). Le mécanisme d'Affleck–Dine crée la charge du condensat C_θ et laisse C_T inchangée. La phrase « la charge est la charge de Noether de τ → τ + cte » vient d'un modèle antérieur (référence AH356), pas de la v26. Dans la v26, **l'horloge n'est pas dans le rotor** : la phase du condensat est verrouillée sur l'horloge par L_TΨ, mais l'horloge est un champ distinct, et C_T > 0 est nécessaire [D, lecture des équations].

## Résultats

| Question | Retenu | Contenu |
|---|---|---|
| Q1a | **OUI [D, N]** (E = V) | Tout hamiltonien invariant sous S6 et Spin(5) est scalaire sur (3,3) (lemme de Schur ; 1e-14 à 1e-15) : il ne distingue pas les charges. |
| Q1b | **OUI pour la conservation [D, N]** (E = V) | Avec des trios indissociables, [H, Q123] = [H, Q456] = 0, parce que Q est une fonction du cycle C du trio. Les états chargés mélangent (3,3) et (2,2,1,1) (deux états de charge +2). Tout H réel garde (+1,+1) et (−1,−1) dégénérés : particule et antiparticule de même masse. Les termes à deux corps seuls ont la symétrie S3 × S3 : les quatre états (±1,±1) et (±1,∓1) restent dégénérés. **E seul [N]** : un couplage des circulations η Q123 Q456 (η < 0, réel) isole le doublet chargé (+1,+1)/(−1,−1) des duos neutres (894 tirages sur 2 000) ; il est posé, non dérivé. |
| Terme chiral | **[D, C] (V précise E)** | i(C − C†) summé sur les deux trios = −√3 Q : c'est un potentiel chimique, qui sépare les deux signes. E l'excluait comme « masses différentes » ; V montre que **L_TΨ lui-même agit comme un tel terme au niveau du champ** : les deux sens de rotation diffèrent de 2γ/(1 + γ) ≈ 2e-7 de l'énergie au repos (deux méthodes). Avec les signes de l'article, le sens verrouillé sur l'horloge est le plus lourd par quantum : la formule « coûte sinon » vaut pour la valeur du lagrangien, pas pour l'énergie à charge fixée — **signe à revoir par l'auteur** [C]. |
| Q1c | **OUI sous condition [D, C]** (E = V) | La charge totale est un entier conservé et additif sur les trios et les duos si chaque couplage commute avec le cycle de chaque trio pris séparément (pas d'échange de rotors entre trios, orientation fixée). Des liaisons rotor à rotor fixes (1–4, 2–5, 3–6) ne conservent Q que modulo 3 : V montre un passage de Q = +2 à Q = −1 (19 % de population à t = 3, unités arbitraires). Un terme Ψ³ + h.c. devient alors permis. Q123 n'est additive ni unique sur les rotors (orthogonale à tout opérateur à un corps ; dépend de la partition en trios). |
| Production | **[I, O] (V)** | Conflit : un U(1) exact interdit la production d'Affleck–Dine telle qu'écrite (elle demande une brisure de U(1) à haute énergie) ; avec seulement Z3, c'est Ψ³ qui domine, et le calcul de production est à refaire. |
| Q2 aiguille | **[D, C] (E = V)** | Un duo (+1,+1) isolé est stationnaire : sa circulation est constante, rien ne tourne dans le temps. **L'aiguille est la phase du condensat ⟨Ψ⟩ ; le sens de circulation des trios en donne le signe (la charge).** L'image « le sens de rotation est l'aiguille » est retirée. |
| Chute libre | **[D, C] (V précise E)** | Exacte au premier ordre pour tout champ à un corps (l'état réduit d'un singulet sur un site vaut 1/4) ; exacte à tous les ordres pour un champ uniforme fait de l'identité et des générateurs sp(4) collectifs, y compris avec les termes de Q1b et le terme chiral (E = V). **Mais une composante 5-vecteur du champ donne une polarisabilité au second ordre** (V) : un tel champ non uniforme exercerait une force sur la charge. |
| Q3 masse 1–2 eV | **permise, non sélectionnée** | Exclue dans l'architecture v26 (fenêtre thermodynamique de 1111 ; poussée de la chaleur des barres, a_P/g ~ 3e8–1e10, V). Permise dans la nouvelle architecture à deux conditions : cohésion qui n'agit pas sur la charge (σ/m serait 1,5e15–4,8e16 cm²/g), production hors équilibre (relique thermique exclue). Production d'Affleck–Dine : M_UV ≈ 2,1–4,3 M_Pl,red à 1 eV, 1,3–2,7 à 2 eV, contre 40–130 dans la fenêtre du meV (E = V). **Aucune donnée ne sélectionne 1–2 eV** ; les bornes qui tombent ne sont pas des arguments pour cette masse (V). Boson requis pour la masse des naines. |
| Q4 vide et charge | **[I]** | L'énergie du vide ne peut pas être l'énergie au repos de rotors en nombre conservé : ce nombre se diluerait, alors que ρ_Λ reste constante (V). a*²/4πG = ρ_Λc²/36 ≈ 95 eV/cm³ (E). La polarisation n'est pas un déplacement de masse (séparations de l'ordre du kpc, V). Rotors du vide et de la charge : deux populations, ou une même espèce dont l'énergie au repos du duo est une énergie de configuration propre aux rotors liés. |

## Verdict
- **C1 : OUI sous condition** : la charge du duo est un entier conservé et additif si les couplages respectent le cycle de chaque trio séparément ; sinon elle n'est conservée que modulo 3.
- **C2 : PARTIEL.** L'aiguille et la chute libre (premier ordre ; tous ordres pour un champ générateur) sont établies ; l'image est corrigée ; la polarisabilité 5-vecteur et le signe du terme d'horloge restent à examiner.
- **C3** : 1–2 eV permis dans la nouvelle architecture, non sélectionné ; favorisé seulement par l'échelle de production, qui est elle-même à refaire si seul Z3 survit.
- **C4 — exigences nouvelles de l'image** : une règle de symétrie des couplages (Z3 séparé par trio, ou U(1) postulé) ; un couplage qui aligne les circulations des deux trios ; le terme chiral venu de l'horloge (~γ mc²) ; un écart d'énergie qui protège les duos contre la composante 5-vecteur et contre l'échange de rotors avec le vide ; une production qui donne la bonne brisure de U(1) ; une masse qui soit une énergie de configuration ; un sens précis pour les étiquettes de site et la statistique si les rotors sont identiques.

## Ce que le dossier ne doit pas affirmer (fusion E et V)
1. Que la charge de la v26 est la charge de Noether du décalage de l'horloge : c'est le nombre de bosons ; C_T est distincte.
2. Que l'horloge est dans le rotor.
3. Qu'un duo isolé porte une aiguille, ou que la circulation tourne dans le temps.
4. Que Q123 est additive sur les rotors, ou que la charge est conservée comme un entier sans condition sur les couplages.
5. Que des couplages invariants sous S6 × Spin(5) distinguent les charges.
6. Que les états chargés sont les singulets de (3,3) (ils mélangent (3,3) et (2,2,1,1)).
7. Qu'un hamiltonien réel sépare (+1,+1) de (−1,−1), ou qu'un terme chiral autre que celui de l'horloge est naturel.
8. Que la charge tombe librement à tous les ordres sous tout champ du vide (composante 5-vecteur : polarisabilité au second ordre).
9. Que 1–2 eV est sélectionné ou favorisé par les données.
10. Que la production d'Affleck–Dine s'applique telle quelle à une charge U(1) exacte, ou que Ψ³ est absent avec Z3 seul.
11. Que la section efficace de cohésion s'applique à une charge en chute libre stricte.
12. Que l'énergie du vide est l'énergie au repos de rotors de même espèce que la charge.
13. Que le couplage des circulations η Q123 Q456 est dérivé (posé ; V ne l'a pas testé).
