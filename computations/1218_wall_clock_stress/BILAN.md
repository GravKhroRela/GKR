# 1218 — BILAN : le vide comme superfluide — l'horloge ne tient pas la paroi

18 décembre 2026. Dossier à temps limité ; analyse de V (V/V_1218.md, lib1218.py, quatre scripts et leurs sorties), relue par E. Protocole écrit avant le calcul.

## Image
On espérait que le vide, détendu à l'intérieur du domaine et tendu au dehors, pousse sa frontière comme une membrane. En fait l'horloge se détend sans se comprimer à côté : le surplus s'en va au loin, réparti dans tout le fond, et la seule tension qui reste à la paroi est la pénalité elle-même, déjà comptée, qui tire vers l'intérieur.

## Résultats (V)
- **Q1 — C1 = OUI [D, N].** Avec T = t + ξ, K = K₀ − Δξ ; l'équation de l'horloge donne K = (K₀ + A)/(1 + λ) point par point, sans longueur propre (seule échelle : ℓ_Ψ ≤ 10 pc). L'énergie résolue redonne exactement Π₀λ/(1+λ) (1,00005). La contrainte de l'horloge sur la paroi est une tension isotrope −Π(λ), soit F_K = (1 + a)²Π(λ_c) vers l'intérieur (différences finies à 1e-3) : **c'est le Π(λ) de 1216** ; l'ajouter serait un double comptage. Borne générale : le secteur K ne peut jamais pousser vers l'extérieur (K̄² ≥ 0). La « compression au dehors » n'est pas locale : le déficit sort par une inclinaison des tranches en r⁻² (énergie statique nulle) et se répartit uniformément dans le fond, a ≈ f/(2 − f) ≈ 0,15–1 % (f, fraction du volume en domaines), ce qui pousse aussi vers l'intérieur. Seul terme vers l'extérieur : la complétion Ĉ, 1e-7 à 6e-6 Π₀.
- **Q2 — rien [D, C].** L_TΨ ne contient pas u ; la partie gravitationnelle de ΔQ_T est le lapse, qui s'annule dans le désaccord de phase ; reste ΔQ_T ≤ 2e-9, pression transmise ≤ 2e-14 Π₀. L'image Josephson demanderait une différence de potentiel chimique, que l'équilibre interdit.
- **Q3 — C2 = NON [N, C].** Horloge : 0,50–0,51 Π₀ vers l'intérieur (le Π(λ_c) déjà compté) ; apport vers l'extérieur ≤ 2e-7 du gain manquant ; bilan net des termes nouveaux : +0,0015 à +0,01 Π₀ vers l'intérieur. Aucune paroi large commençant vers 180–250 kpc ne tient.
- **Q4 — C3 = OUI (trivialement).** Seuils 25,2–25,6 / 12,6–12,9 / 6,3–6,4 (+0,3 à +2 %, rapports inchangés) ; stabilité du fond 7,92–8,06 (plus stable) ; vitesse du mode d'horloge = c à 5e-9 près ; pas de bosse (ΔV/V ≤ 7,5e-7).

## Erreurs relevées
1. Protocole : la compression est globale (≈ f/2) et pousse vers l'intérieur.
2. Protocole : la partie gravitationnelle de ΔQ_T est le lapse, qui s'annule dans L_TΨ.
3. Protocole : résoudre l'horloge ne pouvait que redonner Π(λ).
4. Article, « Relaxation de l'horloge » : préciser que l'excédent est uniforme dans le fond, K_fond = K₀(1 + f/(2 − f)), et que la relaxation se fait par inclinaison des tranches, non par le rythme Q_T.
5. Article, « Pourquoi le fond reste non polarisable » : « K̄ = 3H/c partout » ne vaut qu'à O(f/2) ≈ 1e-3–1e-2 près une fois des domaines présents (effet stabilisant) [C].

## Verdict
**Défavorable.** Le secteur de l'horloge ne peut pas pousser une paroi vers l'extérieur : c'est démontré pour tout profil quasi statique. Avec 1215–1217, toutes les voies internes à l'action sont fermées : pression de la charge, suppression des forces vers l'intérieur, réaction de champ des rotors, pression du halo extérieur, contrainte de l'horloge. Tenir la paroi demande un ingrédient qui n'est pas dans l'action.

## Pour la v27
Ajouter à la question ouverte « paroi » : la contrainte de l'horloge est la pénalité elle-même et tire vers l'intérieur ; préciser les deux points 4 et 5 dans l'annexe « Sélection des phases ».
