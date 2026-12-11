# BILAN 1133 — Peut-on relever m à 10–300 eV ?

11 déc. 2026. Le protocole a été écrit avant calcul. E (E/ANALYTIQUE.md) et V (V/RAPPORT_V.md, scripts v1133_*.py) ont travaillé indépendamment.

**Verdict : aucune contrainte observationnelle connue n'exclut m = 10–300 eV, sous l'hypothèse de la v26 (charge produite hors équilibre).** C'est OUVERTE au sens de E, CONDITIONNELLE au sens strict de V. Si la charge était une relique thermique, cette plage serait FERMÉE par Lyman-α.

## Origine des bornes actuelles
- **2e-20 eV : [OBS]**, forêt Lyman-α (pression quantique). Elle n'est pas concernée.
- **1,8 eV : [CONS]**, condensation de la charge des groupes (« Voie de Bose »). Elle tombe avec la piste du halo polarisé tiède.

## Par question (E = V)
- **O1 cosmologie [OBS].** La charge est produite hors équilibre (Affleck–Dine). Elle devient non relativiste dès T_osc ≈ 47–260 TeV et n'est jamais thermalisée (λ = 0 sur le fond).
  - Lyman-α « relique thermique », N_eff et Tremaine–Gunn ne s'appliquent pas.
  - La longueur de Jeans quantique vaut ~3e-10 kpc.
  - Dans la variante « relique thermique », il faudrait g*s ≈ 13–379 au découplage : matière sombre chaude ou tiède, exclue.
  - **Phrase à corriger dans l'article :** « un boson thermique découplé n'en fournit qu'une fraction » n'est vraie que sous ~1–10 eV.
- **O2 amas [OBS].** Ils sont non polarisables, donc sans contact. Les bornes du Boulet (σ/m < 0,7–1,25 cm²/g), des doubles reliques (< 0,22) et des formes de halos sont satisfaites pour tout m. Le centre polarisé de 1131, s'il était retenu, ne pèse que 2–4 % de M(< 250 kpc).
- **O3 galaxies polarisées [OBS] : conditionnelle.**
  - La charge y est déjà un fluide collisionnel dans la fenêtre actuelle. Monter m la fait passer d'un superfluide au repos à un fluide normal tiède.
  - **Nouveau (V) :** ka ≈ 1 vers 80–160 eV. Au-dessus de ~100 eV, la lecture de g en onde s de Born (P) ne tient plus ; σ est plafonné par l'unitarité, mais la charge reste un fluide.
  - **Tests :**
    - formes X des elliptiques (McDaniel et al. 2021) : un halo tiède est plus rond. C'est à calculer une fois la construction tiède écrite ;
    - décalages charge/étoiles dans les fusions de galaxies polarisées : aucune mesure publiée connue qui tranche.

## Quel m pour quoi (V)
| m | Ce qui devient non dégénéré (tiède) |
|---|---|
| 10 eV | cœurs d'amas, Voie lactée au-delà de ~100 kpc : inutile pour le but |
| 30 eV | corotation de la Voie lactée (D ≈ 0,5) ; les naines restent condensées |
| 100 eV | toute la Voie lactée hors bulbe ; centres des naines encore condensés (D = 11–370) |
| 300 eV | centres des naines peu denses (type DDO 154, D ≈ 0,1–0,5) ; les plus denses demandent 350–800 eV |

**Fenêtre de travail : m ≈ 300 eV**, minimum réaliste pour des centres de naines tièdes, compte tenu du plafond de Donato.

## Contraintes de construction (O4)
- **Tombent :**
  - la borne 1,8 eV ;
  - la fenêtre 6e-3–1,2e-2 eV de 1111 ;
  - la poussée ∝ m⁵ de 1117 sous sa forme actuelle (remplacée par la chaleur accumulée dans un fluide qui ne rayonne pas).
- **Restent, et bloquent :**
  - le **thermostat** (1116) ;
  - le **soutien à réécrire** : dans la v26 telle qu'écrite, une charge non dégénérée ne porte pas la loi (1116 Q1) ;
  - la **localité** de 1096 (aggravée à grand m) ;
  - le **calcul Affleck–Dine** à refaire à 10–300 eV (échelle M_UV, Q-balls) ;
  - la **pression de cohésion** 2πGκρ² (π√κ ≈ 1 kpc), indépendante de m, qui survit dans un gaz (avec κ_eff = 2κ pour un gaz non condensé, de mémoire).

## Hypothèse clé non résolue
La production non thermique (Affleck–Dine) tient-elle à 10–300 eV ? Elle est affirmée en principe [D], mais n'a été calculée qu'à ~1 eV [Ca].
