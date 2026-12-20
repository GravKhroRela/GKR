# 1262 — BILAN : porter le moment opposé par des tourbillons, comme ³He-B en rotation

20 décembre 2026. Mode à temps limité : le rapport de V (V/V_1262.md ; v1_tourbillons.py, v2_heritage_loi.py et sorties) tient lieu d'analyse. E l'a relu et a contrôlé n_v = mΩ/(πħ) = 2,5×10⁻²¹ m⁻², Ω t_H = 0,21, J(spin des halos, λ′ = 0,035, R ≈ 250 kpc)/J* ≈ 21 et Ω²r/g_b ≈ 0,36 à 100 kpc et 1,2 à 150 kpc pour cette rotation héritée (rigide).

## Résultats
- **Correction du protocole [D]** : pour des bosons de masse m, κ = h/m et n_v = mΩ/(πħ) ; la formule 2mΩ/(πħ) vaut pour ³He (κ = h/2m).
- **Lecture [D]** : le champ s du §58 de la note est la fonction de courant du réseau de tourbillons ; ∫s dV = L_z^m compte les tourbillons. η est une circulation de 8,6×10²¹ quanta.
- **Coût du réseau [N]** : 10⁻²¹ fois E_orb,min, négligeable.
- **Deux moments séparés, par symétrie et topologie [D, N]** : transférer de θ à la matière exige d'enrouler θ (2,18 fois la marge, §54) ; θ est 3,7×10⁵⁰ fois plus raide que la matière (pas d'analogue du tourbillon de spin-masse) ; le frottement mutuel n'agit qu'à l'intérieur de la charge, en ≥ 33 Gyr/α.
- **Pression et dipôle inchangés** : 𝓡 = −0,1695 ; raideur du réseau 10⁻²⁷–10⁻²⁵ Π₀ ; pas de K_⊥, pas d'effet gyroscopique (Ω/γ ≈ 10⁻⁴).
- **Nucléation [O]** : partir sans tourbillons et charger la rotation exigerait une nucléation en volume que ³He-B ne fournit pas (Ω à 2–7 % du seuil de surface).
- **Échange libre exclu deux fois [N]** : il vide la pression et dégage ≈ 0,9 V² de chaleur (au-delà de la tolérance de 1257). Le réseau lui-même chauffe ≤ 2,5×10⁻⁵ V².

## Alerte [Ca] — la rotation héritée
Le spin des halos de galaxies (λ′ = 0,035, Bullock et al. 2001) donnerait à la charge 15–25 fois J*. Si la charge compacte du cas D le gardait en rotation rigide : champ décalé de 6–17 % à 100 kpc, > 20 % à 150 kpc ; à l'équateur, charge non liée dès 124–176 kpc. Une loi juste à 4,5 % demande λ′ ≲ 0,011 (≈ 1 % des halos). La phrase de la v27 (l. 358, 834) « (v_rot/V)² ≤ 0,02, sans effet » compare à la mauvaise échelle : le bon rapport est Ω²r/g_b, ~20 fois plus grand au bord.
Hypothèses fortes : rotation rigide, tout le moment du halo gardé par la charge compacte, aucune évacuation. **À reprendre** avec un solveur axisymétrique et une répartition réaliste du moment j(r).

## Lecture d'E
Les tourbillons expliquent proprement *où* va le moment (et rendent la note cohérente sur ce point), mais n'aident ni la pression ni le centrage. L'alerte sur la rotation héritée est nouvelle et concerne la v27 elle-même, indépendamment de la note : elle doit être vérifiée en priorité, car elle touche la loi.

## Références vérifiées
Fetter 2009 ; Finne 2003 ; Eltsov–Krusius–Volovik 2005 ; Mäkinen–Eltsov 2018 ; de Graaf et al. ; Eltsov et al. PRL 85 (2000) ; Autti 2016 ; Bullock et al. 2001 ; Rindler-Daller–Shapiro 2012 ; Schobesberger et al. 2021. De mémoire : Kondo 1992 ; q = α/(1−α′) ≈ 1 ; vitesse de front αΩR ; module de Tkachenko ; Kelvin–Tait–Chetaev.
