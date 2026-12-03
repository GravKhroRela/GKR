# Protocole 809 — Terme de « dépairage » : la phase souple cède au-delà d'un état cinétique critique du condensat (κ = 0)

Écrit le 1er décembre 2026, avant tout calcul. Les critères ne seront pas modifiés ensuite. Tout écart sera déclaré hors protocole.

Changement d'action exploré, accepté sur le principe par l'auteur (« pas contre », puis « va y »). Rien n'est adopté sans son accord explicite.

## Étape 1 — Une variable cinétique sépare-t-elle *toutes* les populations ?

Le dossier 807 a montré que σ sépare SPARC et X-COP. Mais les groupes riches doivent aussi être figés : dans MOND, leur dispersion prédite est plus faible que celle observée. Étape préalable bon marché, avant d'écrire le moindre terme.

### Populations
- **(S) Souples requises.** SPARC, 175 galaxies, au point R_last. Halo NFW du condensat, conventions 807 : Moster 2013, Dutton–Macciò 2014, h = 0,674, f_c = 0,84, M* = 0,5 L[3,6].
- **(F1) Figés requis.** X-COP, 12 amas, en R500 et en R200 (fichier xcop_eckert19.csv, conventions 807).
- **(F2) Figés requis.** Les 10 groupes de `untrusted/donnees_astro/contenu/07_amas_groupes_xcop/auteur_milgrom10_groups.csv`, à R_proj. Ce sont des données non fiables :
  - on prend les champs tels quels ;
  - on contrôle σ_MOND < σ_obs pour vérifier que ces groupes exigent bien une phase figée ;
  - un groupe qui ne l'exige pas est déclaré et exclu.

### Variables candidates (calculées identiquement pour toutes les populations)
- **σ**, dispersion 1D du condensat :
  - galaxies : V_max,NFW/√2 ;
  - amas : √(G M200/2R200) ;
  - groupes : σ_obs.
- **Q = ρ̄_c(<R)/σ³**, densité dans l'espace des phases, au sens de Berezhiani–Khoury. ρ̄_c(<R) est la densité moyenne du condensat dans R :
  - galaxies : f_c M_NFW(<R_last) ;
  - amas : M_HSE − M_b ;
  - groupes : (1 − f_b,tot) M_dyn, avec M_b = M* (1 + f_gas/(1 − f_gas)) si f_gas est la fraction de gaz de la masse baryonique. Déclarer la lecture retenue.
- **ν = σ²/(g_N R)**, rapport cinétique sans dimension (information seulement, pas de critère).

### Critère E1
Une variable X sépare si les deux ensembles suivants sont disjoints, avec une marge d'au moins 0,05 dex :
- l'intervalle [min, max] des galaxies S ;
- l'intervalle [min, max] de F1 ∪ F2 (dans le sens physique attendu : figé pour σ grand ou pour Q petit).

On calcule aussi N_S,ok, le nombre de galaxies S du bon côté du meilleur seuil qui garde tous les F figés.

| Résultat | Verdict |
|---|---|
| N_S,ok ≥ 158/175 pour au moins une variable | **E1 PASSE** |
| Sinon | **E1 ÉCHOUE**. Les étapes 2 et 3 ne sont pas lancées ; rapport et retour à l'auteur. |

## Étape 2 (seulement si E1 passe) — Écriture du terme et contrôles analytiques

Terme proposé, construit sans champ nouveau à partir de Ψ et du filtre 𝒲_{ℓΨ} déjà présent :
- σ² = 𝒲[|DΨ|²]/𝒲[|Ψ|²] − |𝒲[j]/𝒲[ρ]|² (unités ħ/m) ;
- L_dep = −λ(u) ρ_c Φ(σ²/σ*²), avec Φ = 0 sous 1 et Φ croissante au-delà ;
- forme analogue si c'est Q qui passe.

Contrôles :
- **D1.** σ² ≥ 0 (Cauchy–Schwarz). Validité du lissage : ℓ_Ψ ≫ ħ/(mσ) pour la masse m admise.
- **D2.** Concavité en λ conservée.
- **D3.** Partie principale de l'équation de Ψ : vitesses caractéristiques ≤ c, et absence de mode supraluminique.
- **D4.** Cosmologie : u = 0 inchangé (le terme est pondéré par λ, et le condensat cosmique est froid).
- **D5.** Le seuil σ* (ou Q*) est-il fixé par des constantes déjà présentes ? Sinon, c'est un paramètre nouveau, déclaré A.

## Étape 3 (seulement si E1 passe et si D1 à D4 passent) — Rejeu

Avec le terme et une pénalité relâchée (c_self ∈ {1 ; 1,5 ; 2}) :
- **(a)** couverture SPARC statique, conventions 801-C et 807-G1 ;
- **(b)** X-COP 12/12 et groupes figés ;
- **(c)** accrétion 805 au pas Δt ≤ 0,0125 Myr, pour les 5 galaxies.

Critères de succès :
- (a) ≥ 0,8 ;
- (b) tous les F figés ;
- (c) ≥ 4/5 galaxies avec M_c/M_ph ≤ 0,05 et R_w ≥ R_last.

## Organisation

- E et V indépendants, dans 809_depairage/E et 809_depairage/V.
- python3 -I -B, numpy et scipy. Rien dans /tmp, aucun kill.
