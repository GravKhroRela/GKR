# 1255 — BILAN : vérification de la note de l'auteur « Rotation interne et thermodynamique des domaines galactiques »

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1255.md ; bibliothèques lib1255, lib_dipole, lib_thermal, lib_fp ; scripts v1–v10 et sorties) tient lieu d'analyse. E l'a relu. Sorties à ne pas lire comme résultats : v9_stock_out.txt (remplacé par v9b/v9c), v6_Ku*, v6b*, v6c* (remplacés par v6d*), lignes B et C de v2_profile_out.txt. La note (version courte) n'est pas publiée.

## Q1 — Recontrôle [D, N]
- Profils A, B, D reproduits à la dernière décimale (D : p = 1,2150 ; R_c = 172,5 ; R₅₀ = 549,86 ; écart 4,51 %). Cas C : p, d, R₅₀ concordent ; colonnes de bord non confirmées (solveur non convergé) [O].
- Stabilité radiale confirmée (un mode négatif local, aucun après la mise à jour de rang un ; rapport −6,416 ; identité d'échelle juste).
- Dipôle : 𝓡 = −0,16955 (analytique = différence finie) ; min H₁ = −0,21485 ; croissance 6,25 Myr. Θ₉₉, températures et ΔS justes.

## Q1-bis — Masse 1 eV [N, Ca]
T ≈ 0,52 mK, s_T ≈ 64 km/s, part normale ≈ 1,4 %. Le critère à 99 % demande E_c ≥ 0,17 eV. Résultat très dépendant de la boîte de 4 Mpc. ΔS > 0 reste.

## Q2 — K_u dans la fenêtre des naines [N]
Rappel radial tenu pour k = 0,125–0,42. 𝓡 négatif pour tout k (−0,08 à −0,20 ; croissance 5,3–6,7 Myr) : aucun k ne l'annule. Dès k ≈ 2 (ou η fixé), d > 1 : la rotation coûte plus que la chaleur latente, le domaine expulse sa charge.

## Relation exacte b_f·d = 2p [D]
La taille d'un domaine soutenu par la rotation est fixée par sa densité moyenne : R_f ≈ (3M_c/8πρ₀)^{1/3} ≈ 560 kpc (Voie lactée). Pour une naine, ce rayon est plus petit que l'épaisseur de la paroi : pas de domaine à cœur actif (un essai, non convergé) [Ca].

## Q3 — Lentilles et inventaire [N]
Avec le stock de la note, la loi ne tient que jusqu'à ≈ 190 kpc (exclu par 1254). Avec ×1,2–×6, taille et pression tiennent (domaine ∝ M^{1/3}), loi jusqu'à 0,52 Mpc au mieux ; ×7–10 pour 0,6–0,9 Mpc. Le dipôle s'aggrave avec le stock.

## Q4 — Stabiliser le dipôle [N, P]
- **Seul levier qui marche sans rien casser de ce qui a été testé : un coût transverse d'alignement**
  E_⊥ = (K_⊥/2)∫|∇u − (q̂·∇u)q̂|², analogue des constantes de Frank d'un nématique ; nul pour toute solution sphérique (∇u ∥ q̂).
  - Pour l = 1, le terme angulaire est multiplié par (1 + k_⊥).
  - **min H₁ = 0 à k_⊥ = 0,286** (K_⊥ ≈ 1,1×10²⁹ J/m) ; 𝓡 = 0 dès k_⊥ = 0,23 pour la forme de la note ; à k_⊥ = 0,5, min H₁ = +0,16.
  - Effet secondaire favorable : pour un satellite, la marge « une seule polarisation » croît d'au plus ~1,2 ; plancher du Grand Nuage abaissé, fenêtre de K_u un peu élargie.
- Ancrage à g_b : coefficient ≈ 120–150, polarise les amas, viole l'équivalence. Horloge : nulle. Rotation orbitale : ne règle pas l'axe z (Kelvin–Tait–Chetaev) et exigerait une paroi à ≈ 0,7 c.

## Q5 — État non linéaire [N]
À charge figée, l'énergie baisse jusqu'à un décalage ≈ 450 kpc (−4,6×10⁵¹ J) : la galaxie se retrouve dans la paroi (λ ≈ 0,7–0,8 sur la charge), la loi est cassée. Cause : d = 0,88, la charge retient à peine son domaine.

## Prix caché [O]
Dans le cœur, la rotation consomme 88 % de la chaleur latente : il reste σ*²(1 − d) pour lier la charge. Les seuils de sélection de la v27 (naissance, coexistence, Hardy, satellites) sont à recalculer avec σ*²(λ − dh).

## Propositions pour la v27 (non appliquées)
Paroi : question ouverte, avec le gain de taille. Ajouter K_⊥ (à dériver de la cellule de rotors). Recalculer la sélection avec σ*²(λ − dh). Limite des naines. Partie thermique à 1 eV.

## Lecture d'E
Le K_⊥ de V et le terme |ŵ×∇λ|² proposé par E après lecture de la version longue de la note sont la même idée ; la forme de V ne dépend que de la direction q̂ (pas de w²), ce qui évite la petitesse du champ dans la paroi. C'est l'analogue d'une raideur anisotrope rapportée à un axe d'ordre orienté par le champ, comme dans ³He-A (ℓ̂) ou les nématiques. Elle devient la piste prioritaire des dossiers 1258–1262.
