# 1201 — BILAN : peut-on démontrer g²/4π = Gm²/ħc, ou u_pol''(0) = 4πG, à partir du hamiltonien des six rotors ? NON — la condition est équivalente à une identification de G

18 décembre 2026. E : E/ANALYTIQUE.md (avec l'amendement A). V : V/V_1201.md, v1201_checks.py (code et raisonnement indépendants, n'a pas lu E). Demandes de l'auteur : démontrer à partir du hamiltonien des six rotors que g²/4π = Gm²/ħc, puis que u_pol''(0) = 4πG.

## Résultats

| Question | Retenu | Contenu |
|---|---|---|
| Q1 | **NON démontrable [D] (E = V)** | Le hamiltonien R57 n'a que (M, t, d, ħ, c). Preuve de V : garder H et remplacer G par λG ; tout ce que H permet de calculer est inchangé, alors que Gm²/ħc est multiplié par λ. H fournit au plus g²_eff = F(M/t). La condition fixe donc une échelle microscopique en unités de Planck, ou définit G par les rotors (gravitation induite à la Sakharov). |
| Q2 | **OUI, avec réserve [D] (E = V)** | Si la raideur de flux par lien est d'ordre n en M/t, J = κt(M/t)^n, l'universalité entre porteurs élémentaires impose n = 2 ; la condition devient κd² = πℓ_P², soit G = κd²c³/(πħ), indépendante de la masse du porteur. κ ~ 1 : réseau planckien (d ≈ 1,8 ℓ_P, M/t ~ 1e-30). d = 84 µm : κ = 1,2e-61, la hiérarchie (ℓ_P/d)² déplacée dans κ ; et M/t ≈ 5–10, où un développement en M/t n'a pas de sens (V). **Réserve (V)** : un flux de Gauss qui compte des quanta ne peut pas être universel pour les états liés : il donne à une paire la charge 2m au lieu de (2M − B)/c² (écart B/Mc²) ; un couplage universel à l'énergie demande un spin 2 (Weinberg). |
| Q3 | **NON [D] (E = V)** | La borne de R57 (p. 7–8) donne, par quantum de flux, une raideur J ≤ 144π t (kd)² (V) : ordre n = 0 (raideur de Pauli), il manque deux puissances de M/t, et la dépendance en k est fausse (pas de 1/k²). |
| Q5 / C4 | **NON démontrable [D] (E = V)** | u_pol''(0) a exactement la dimension de G (E) ; u_pol''(0) = 2Jd/m², donc u_pol''(0) = 4πG ⇔ g²/4π = Gm²/ħc ⇔ κd² = πℓ_P² si n = 2. Avec n = 2, u_pol''(0) = 4κd²c³/ħ, propriété du seul réseau (E). Dans la représentation par rotors du brouillon, u''(0) = ε_Λ(4πG/B)²𝓕''(0) (V) : **𝓕''(0) = 1 est démontré** (tangence ; coefficient quadratique de 𝒰₁ = (4(1 + g₂) − 1)p²/2 avec g₂ = −½, V) ; **le facteur 4πG est posé** (ε_Λ = B²/4πG). |
| Failles (V) | **[D, N, Ca]** | (1) Un flux entier sans terme magnétique **confine** : l'énergie minimale d'une paire de charges opposées est J × distance L1 (corde linéaire, vérifié par programmation linéaire en entiers) ; le coût 4πG/k² demande une phase de Coulomb, donc un terme plaquette dominant, absent de R57 ; le flux y fluctuerait d'environ 1/g ~ 1e29 quanta par lien, et son caractère entier ne jouerait plus. (2) v = c ne fixe que le produit des coefficients électrique et magnétique ; le coût statique dépend du seul coefficient électrique. (3) Aucun modèle connu ne donne la condition sans poser la hiérarchie : Sakharov a la forme G ∝ d²/N mais se couple à T_μν (spin 2) ; l'électrodynamique induite donne g² ~ 1/ln(Λ/m), ~60 ordres de grandeur trop grand ; liens quantiques et glace de spin, α ~ 1e-2–1e-1 (de mémoire, non revérifié). (4) ε_Λ = B²/4πG = 6,2e-10 J/m³ voisin de ρ_Λc² = 5,3e-10 J/m³ : la coïncidence connue a0–Λ [Ca]. |

## Verdict
- **C1 : NON [D].** La condition ne découle pas du hamiltonien : G n'y figure pas.
- **C2 : OUI, avec réserve.** Le principe d'équivalence (porteurs élémentaires) fixe n = 2 et réduit la condition à κd² = πℓ_P² ; il ne couvre pas les états liés (spin 2 requis).
- **C3 : NON.** R57 est d'ordre n = 0, sans 1/k².
- **C4 : NON démontrable.** u_pol''(0) = 4πG équivaut à la condition ; dans la représentation par rotors, 𝓕''(0) = 1 est démontré, 4πG posé.
- **Lecture** : la relation est une identification de G par la raideur des rotors (gravitation induite), naturelle seulement pour un réseau planckien ; elle déplace la hiérarchie sans l'expliquer. Le modèle n'est pas un modèle quantique de la gravitation : G est une donnée, la métrique des baryons est celle de la RG classique, et un flux vectoriel ne peut pas porter un couplage universel à l'énergie.

## Ce que le dossier ne doit pas affirmer (fusion E et V)
1. Que la condition (ou u_pol''(0) = 4πG) est démontrée à partir du hamiltonien.
2. Que « rotor bloqué = ½y² » démontre le facteur 4πG (il démontre 𝓕''(0) = 1).
3. Que v = c fixe la constante de couplage.
4. Que R57 a le bon ordre en M/t ou contient le coût 4πG/k².
5. Qu'un flux entier avec le seul terme électrique donne une interaction coulombienne (corde linéaire).
6. Que la condition est naturelle pour d = 84 µm (κ ≈ 1e-61).
7. Que l'universalité s'étend aux états liés.
8. Que Sakharov, l'électrodynamique induite, les liens quantiques ou la glace de spin donnent la condition.
9. Que le modèle est un modèle quantique de la gravitation.
10. Que la proximité ε_Λ ≈ ρ_Λc² dérive quoi que ce soit.
11. Que κ est calculé, ou que le processus du second ordre existe dans les six rotors.
