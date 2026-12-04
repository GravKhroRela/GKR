# Protocole 833 — Conditions physiques entre z ≈ 2 et z ≈ 0,2 : un critère local remplace-t-il l'horloge de 832 ?

Écrit le 2 déc. 2026, avant tout calcul. Les critères ne changent pas après.

## Point de départ (832, E = V)
Seule la paire (ρ_c/σ_c³, z) sépare les zones A (condensat absent exigé : SPARC, KiDS isolées) des zones P (présent exigé : linéaire, Lyman-α, X-COP, groupes), avec une bascule entre z* ≈ 2 et z* ≈ 0,2. L'obstacle à une règle locale est la zone KiDS au-delà de R200 (froide, non virialisée) face au gaz de Lyman-α.

## Partie I — Inventaire (avant les tests)
Recenser, avec valeurs à z = 5, 2, 1, 0,63, 0,3, 0,2, 0 (Planck 2018 : H0 = 67,4, Ω_m = 0,315, Ω_Λ = 0,685, Ω_b = 0,049) :
1. H(z), c·H(z) comparé à a0 (a0 ≈ cH0/2π ?), ρ_crit(z), ρ̄_m(z).
2. Ω_Λ(z), époque d'égalité matière–Λ, passage décélération → accélération (q = 0).
3. Taux de croissance f(z) ≈ Ω_m(z)^0,55 et arrêt de la croissance linéaire.
4. Événements baryoniques : pic de formation stellaire et d'activité AGN (z ≈ 2), réionisation de He II (z ≈ 3), température de l'IGM.
Pour chaque item, dire si un condensat sans collision peut y être sensible directement (gravitation, expansion) ou seulement via les baryons.

## Partie II — Variables candidates (liste fermée)
Évaluées sur les mêmes zones et points que 832 (mêmes conventions ; chaque point garde son z) :
- **L1** ρ_c/ρ_Λ (ρ_Λ constante : variable locale).
- **L2** ρ_c/ρ_crit(z) (équivaut à t_dyn·H).
- **L3** ρ_c/ρ̄_m(z) (surdensité).
- **L4** g_N/(c H(z)) ; **L5** g_b/(c H(z)) ; **L6** g_c/(c H(z)), avec g_c = g_N − g_b.
- **L7** σ_c/(H(z) r), rapport vitesse interne / flot de Hubble au rayon r (0 si froid).
- **G1** Ω_Λ(z) ; **G2** q(z) (globales : horloges physiques, comptées comme z).

## Tests (identiques à 832)
- Une variable sépare si un seuil laisse toutes les zones A d'un côté et toutes les zones P de l'autre (étendues 5–95 % ; complètes pour P1 et P2).
- Une paire sépare si une règle ET ou OU (sens libres), testée sur les points rognés 5–95 %, ne classe mal aucun point.
- Paires testées : toutes les paires parmi {L1…L7} et les variables locales de 832 (ρ_c, σ_c, g_b, g_N, M_b/M_c, |Φ|/c², ρ_c/σ_c³, virialisé).

## Verdicts
- **T1 — CRITÈRE LOCAL ÉMERGENT** : une variable ou une paire sans G1, G2 ni z sépare, **et** s'écrit avec les champs GKR (g_b, g_c, g_D, a0) et des constantes cosmologiques déjà présentes (H, Λ, c), sans constante nouvelle autre qu'un nombre d'ordre unité.
- **T2 — CRITÈRE LOCAL NON ÉMERGENT** : une séparation locale existe mais demande une constante nouvelle (ex. seuil en ρ/σ³).
- **T3 — HORLOGE PHYSIQUE** : seule une paire avec G1 ou G2 sépare ; nommer l'horloge (Λ ou accélération) et l'époque de bascule qu'elle impose, et la comparer à l'intervalle 0,2–2.
- **T4 — RIEN** : aucune séparation sans z brut.

## Méthode
E calcule (`E/e_833.py`). V refait tout indépendamment à partir de ce protocole, du protocole 832 et des données, sans lire aucun E/. Python 3 -I -B, numpy/scipy.
