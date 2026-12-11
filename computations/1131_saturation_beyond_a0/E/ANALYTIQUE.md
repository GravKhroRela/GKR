# 1131 — E : analyse

## Q1 — Forme dans l'action : PARTIEL
- Dans la v26, toute la charge d'un domaine polarisé porte la polarisation, P_c = −Dφ_c, et paie 𝒰1(q). Le soutien n'est pas optionnel. C'est la loi qui fixe l'équilibre de la charge au repos.
- **Si le partage soutenue/libre était un degré de liberté fixé par minimisation d'énergie, l'énergie choisirait ρ_s = 0 partout.** La charge libre ne paie rien et reçoit la même chaleur latente (P1). La loi disparaîtrait alors aussi des galaxies. Le partage ne peut donc pas être « libre » : il faut une règle qui dise quelle charge est soutenue.
- **Lecture naturelle tirée des rotors.** Une couche alignée ne répond plus. Au-delà de la saturation, le supplément de charge ne peut plus être pris en charge par la polarisation, et le soutien est plafonné à la valeur qui correspond à q = a0. Le partage est alors fixé par le champ, et non par l'énergie : la partie soutenue est la plus grande possible compatible avec p_s ≤ a0 (« la polarisation prend tout ce qu'elle peut »). Il faut l'énoncer comme un postulat de saturation (P) ; il ne se déduit pas de L_II tel qu'écrit.
- **Principe d'équivalence intact.** La partie libre a m_i = m_g et ne reçoit aucune force autre que la gravité. La partie soutenue est inchangée.
- **Dynamique au bord de la saturation.** 𝒰1' = p + 𝒱' diverge quand p tend vers a0 : la force de soutien sur la partie soutenue est infinie au seuil. Avec la saturation, l'excès franchit ce seuil en devenant libre au lieu d'être repoussé. Il faut donc une description à deux populations dans le même domaine.

## Q2 — Domaine polarisé central des amas (calcul : out_e1131.txt)
- Coût plafonné : 𝒰1(a0)/4πG = 13a0²/(24πG). Une région où q ≥ a0 est polarisable dès que ρ > ρ_sat = 13a0²/(24πGσ*²) = **7,95e6 M☉/kpc³**. Cette densité ne dépend que de a0 et σ*.
- Rayon du domaine central (densité NFW de la charge supérieure à ρ_sat) :

  | M200 | 3e13 | 1e14 | 4e14 | 1e15 | 2e15 |
  |---|---|---|---|---|---|
  | r_p (kpc) | 15 | 21 | 29 | 36 | 42 |

  Avec la barrière de la v26, ces centres sont tous figés.
- **L'échelle de 15–40 kpc, qui dépend peu de la masse, est celle des cœurs observés** (Newman : ⟨log r_core⟩ = 1,14, soit ~14 kpc, entre 10 et 20 kpc). C'est une coïncidence à examiner, pas encore un test : r_p est la taille du domaine, pas le rayon de cœur ajusté.
- Le trou central figé du groupe de 1,2e13 (1124) disparaît : le groupe est polarisable de 0 à 0,21 R500.

## Q3 — Non-régression
- (a) **SPARC :** la loi donne q = ψ(g_b) < a0 partout (𝒱' diverge en a0). Aucun point n'est touché.
- (b) **Seuil groupes/amas :** inchangé hors du centre (5e12 : 1,98 R500 ; 1,2e13 : 0,21 R500). Le seul changement : 2,5e13 gagne un centre polarisé jusqu'à 0,035 R500 (~15 kpc).
- (c) **Coma :** r_p = 38 kpc. Les 11 UDG sont au-delà (188 kpc ou plus en projection), donc 1126 est inchangé.
- (d) **X-COP :** la quantité de charge ne change pas. Masses inchangées.

## Q4 — Devenir de la charge libre dans le domaine central
- (i) **Fenêtre m ≤ 1,8 eV.**
  - Le contact est actif (λ = 1) : t_coll ~ 1e-5 Gyr à 6e-3 eV, beaucoup moins au-delà (1130).
  - La dégénérescence vaut D ≥ 1e3 : la charge libre se thermalise puis se condense.
  - Le condensat libre n'est pas soutenu, car la capacité est saturée. C'est une poussière froide sans pression, que le radiateur prive d'énergie : elle tombe vers le centre en un temps de chute libre (~0,05–0,1 Gyr à 30 kpc).
  - **Effet : la pointe est creusée, pas aplatie (C4 : aggrave).** La saturation ouvre bien un domaine polarisé central à la bonne échelle, mais le radiateur et la condensation y produisent un effondrement dissipatif de l'excès.
- (ii) **Hors fenêtre (m ≳ 10–30 eV, non dégénérée, fluide).**
  - Plus de condensation. L'évaporation est faible dans un fluide (perte par la surface seulement).
  - La charge libre se comporte comme un gaz chaud autogravitant : une sphère isotherme ou un polytrope, chauffé par l'accrétion et les fusions.
  - Le rayon de cœur d'une sphère isotherme r_c = (9σ²/4πGρ0)^½ vaut ~15–30 kpc pour σ ≈ 450–500 km/s et ρ0 ≈ 3–5e7 (1130).
  - Le domaine central (15–40 kpc) a donc la bonne taille pour contenir un tel cœur. Indicatif : il faut encore le thermostat (σ fixé) et les autres bornes observationnelles sur m.

## Lecture attendue
- ADMISSIBLE si l'on accepte le postulat de saturation.
- Le domaine central apparaît à la bonne échelle (C3 OUI).
- Dans la fenêtre actuelle de m, l'excès s'effondre (C4 aggrave). Hors fenêtre, un cœur fluide est plausible.
- La saturation est nécessaire au halo polarisé tiède des amas, mais pas suffisante : il faut aussi lever le verrou de Bose (m) et trouver le thermostat.
