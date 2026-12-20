# 1263 — V — Échelles candidates pour a_s (écrit AVANT toute comparaison numérique avec |a| dans la paroi ou avec le seuil de stabilité)

Règle : chaque candidat est une combinaison déjà présente dans la v27 ou dans les théories khronométriques citées, écrite sans regarder le seuil. Les valeurs numériques seront calculées ensuite (v1_echelles.py) ; aucun candidat ne sera ajouté après coup sans être signalé comme tel.

| # | candidat | définition | origine |
|---|---|---|---|
| C1 | a₀ | 1,132×10⁻¹⁰ m/s² = cH_Λ/√24 | échelle de la loi (v27) ; échelle des fonctions de a/a₀ de Blanchet–Marsat, Sanders, Flanagan, Blanchet–Skordis |
| C2 | α a₀ | α = 3×10⁻⁶ (raideur khronométrique v27) | « α a₀ » du protocole |
| C3 | √α a₀ | | racine de la raideur khronométrique (le bloc 𝓛_kh est quadratique en a, une échelle d'accélération issue d'un rapport de coefficients quadratiques entre naturellement en √) |
| C4 | cH₀ | H₀ = 67,4 km/s/Mpc | échelle cosmologique du protocole |
| C5 | cH_Λ | H_Λ = √(Λ/3) c, cH_Λ = √24 a₀ | idem, version Λ de la v27 |
| C6 | a_s → 0 | F ≡ 1 (direction seule) | « limite non analytique » : terme qui ne dépend que de â, non analytique en a = 0, à la manière des fonctions de |a| de Blanchet–Marsat |
| C7 | a_Π = √(8πG Π₀) = a₀ √(2/B) | égalité densité d'énergie de champ a²/8πG = Π₀ | échelle interne de la paroi GKR (Π₀ et G seulement) |
| C8 | a_K = √(4πG K_u)/L = a₀/√B | égalité de la raideur du terme et de la raideur newtonienne de la direction du champ (voir Q2 : rétroaction) | échelle interne (K_u, L, G) ; identique à C7 à √2 près |
| C9 | σ*²/L | vitesse de la chaleur latente sur la longueur de paroi | échelle interne (σ*, K_u, Π₀) |
| C10 | c²/L | |a|·L = 1 (courbure du feuilletage à l'échelle de la paroi) | échelle « naturelle » d'un développement en dérivées de l'horloge |

Non retenus comme candidats (numérologie) : facteurs 2π, 1/6, 72 appliqués à a₀ ; tout multiple choisi pour tomber sur le champ de la paroi.
