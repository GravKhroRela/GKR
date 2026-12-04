# Protocole 809b — Q(r) au cœur des amas et des groupes : le critère « souple si Q > Q* » laisse-t-il figés les centres ?

Rédigé le 1er décembre 2026, avant tout calcul. Les critères ne seront pas modifiés ; tout écart sera déclaré « hors protocole ». Les conventions sont celles de l'étape 1 de 809, sauf mention contraire.

## Définitions

- **Q(r)** = ρ̄_c(<r) / σ³. Unités : M☉ kpc⁻³ (km/s)⁻³.

**Seuil Q\*.** On prend la plus petite valeur de Q à R_last parmi les 175 galaxies SPARC, en convention principale. On l'abaisse de 0,02 dex (Q*_bas) pour tenir compte de la marge.

**Galaxies.** Halo NFW de 807/809, σ constant = V_max,NFW/√2 (M200 total, sans f_c).

**Amas X-COP (12).**
- NFW de masse M200 = MHSE200 et de concentration c200, toutes deux tirées du fichier.
- Condensat : ρ̄_c = (1 − f_b) ρ̄_NFW, avec f_b = f_gas200 + 0,010.
- σ = √(G M200 / 2R200), constant.

**Groupes (les 9 retenus en 809, Ursa Major exclu).**
- NFW dont M200 est fixé par la condition (1 − f_b) M_NFW(<R_proj) = M_dyn − M_b (lecture A de 809).
- Concentration : Dutton–Macciò 2014, avec h = 0,674.
- f_b = M_b / M_NFW(<R_proj) est pris constant sur tout le profil.
- σ = σ_obs, constant.

## Calcul

Pour chaque amas et chaque groupe :
- évaluer Q(r) sur r ∈ [5 kpc ; R500] (amas) ou [5 kpc ; R_proj] (groupes) ;
- en déduire r_s, le plus grand rayon où Q(r) ≥ Q\*. On pose r_s = 0 si Q < Q\* partout.

## Critère (convention principale, avec Q\*)

On note :
- r_s,max(amas) : le plus grand r_s parmi les amas ;
- r_s,max(groupes) : le plus grand r_s parmi les groupes ;
- N_g,30 : le nombre de groupes avec r_s > 30 kpc.

| Verdict | Condition |
|---|---|
| **PASSE** | r_s ≤ 10 kpc pour tous les amas et tous les groupes : le cœur souple éventuel reste dans la galaxie centrale, là où les baryons dominent. |
| **PARTIEL** | Les amas respectent r_s ≤ 10 kpc et N_g,30 ≤ 2. |
| **ÉCHOUE** | Dans tous les autres cas. |

## Variantes (information, sans changer le verdict)

1. Seuil abaissé à Q*_bas.
2. Densité locale ρ_c(r) au lieu de la moyenne ρ̄_c(<r). Q\* est alors recalculé de la même façon sur les galaxies.
3. Profil σ(r) de Jeans isotrope NFW pour toutes les populations. Q\* est alors recalculé sur les galaxies.
4. Rayon souple des galaxies r_s,gal, défini par Q(r_s,gal) = Q\*, donné en distribution. C'est la prédiction de taille des domaines souples.

## Organisation

- E et V travaillent indépendamment, dans 809_depairing/E et 809_depairing/V. Les fichiers portent le suffixe _b.
- Outils : python3 -I -B, numpy et scipy.
- Interdits : écrire dans /tmp, tuer un processus.
