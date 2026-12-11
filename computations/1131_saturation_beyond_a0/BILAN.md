# BILAN 1131 — Saturation du soutien au-delà de a0

11 déc. 2026. Le protocole a été écrit avant calcul. E (E/ANALYTIQUE.md, e1131.py) et V (V/RAPPORT_V.md, q1–q4) ont travaillé indépendamment.

**Verdict : NON ADMISSIBLE en l'état (C1), sans être rejetée (C2 OUI).** Même posée comme règle, la saturation ne serait pas prometteuse dans la fenêtre actuelle de m : C4 creuse la pente.

| Critère | E | V | Retenu |
|---|---|---|---|
| C1 (s'écrire dans l'action) | PARTIEL : postulat nécessaire | NON : règle ou champ nouveau nécessaire | **NON** |
| C2 (non-régression) | OUI | OUI | **OUI** |
| C3 (domaine central) | OUI | OUI | **OUI** |
| C4 (pente) | creuse | creuse (pour m ≳ 1,5e-3 eV) | **creuse** |

## Q1 — Pourquoi la saturation ne sort pas des rotors (V, confirmé par E)
- **Les rotors donnent une barrière, pas un plafond.** La polarisation des rotors n'atteint a0 qu'à champ infini (p/a0 = 0,99972 demande g = 119 a0). Le soutien 𝒰1'(p) ≈ 2a0/s diverge en a0 : une partie « soutenue au plafond » ne peut jamais être en équilibre.
- **Si le partage soutenue/libre était laissé à l'énergie, tout serait libre partout** : ni soutien, ni loi, et tout serait polarisable au-dessus de la densité de naissance.
- **Les trois écritures internes échouent :**
  - contre-polarisation du vide : n_vac < 0 sur 290 kpc, interdit ;
  - coût plat 𝒰1(min(|X|, a0)) : non convexe, soutien nul au-delà et infini juste en dessous ;
  - deux populations au même point : demande un second champ.
- **Principe d'équivalence :** il n'est intact que si le soutien est une force par unité de masse commune à toute la charge en un point. La « partie libre » se réduit alors à un soutien moyen réduit.

## Q2 — Domaine polarisé central (E = V)
- ρ_sat = 7,95e6 M☉/kpc³ ; la naissance spontanée demande 1,23 ρ_sat.
- r_p = 15 / 21 / 29 / 36 / 38 / 42 kpc pour M200 = 3e13 / 1e14 / 4e14 / 1e15 / 1,3e15 / 2e15, soit environ 0,025–0,036 R500. C'est l'échelle des cœurs observés.
- Le trou central figé du groupe de 1,2e13 disparaît.

## Q3 — Non-régression (E = V)
- **SPARC :** 0 point sur 3391 touché.
- **Seuil groupes/amas :** inchangé (M500 = 2,22e13).
- **UDG de Coma :** toutes hors du domaine central (≥ 5 r_p).
- **X-COP :** inchangé.

## Q4 — Devenir de la charge libre
- **(i) Fenêtre m ≤ 1,8 eV : CREUSE (E = V).**
  - Le domaine est opaque au-dessus de m ≈ 1,4e-3 eV, et la dégénérescence vaut 3e3–3e12.
  - L'excès condensé, non soutenu, tombe en chute libre en 15–60 Myr jusqu'à une boule de ~1 kpc tenue par la pression de contact.
  - Les orbites qui plongent dans le domaine l'alimentent de 12–15 fois cet excès : M(<100 kpc) augmente de 39–65 %.
  - Un objet sombre de 1e12–1e13 M☉ sur ~1 kpc est exclu par la cinématique des BCG et les lentilles fortes.
- **(ii) Régime fluide non dégénéré (indicatif) : pas de cœur (V, qui corrige E).**
  - Un équilibre de Jeans isotrope est déjà hydrostatique, et l'entropie croît vers l'extérieur (stable).
  - Seul un mélange complet de l'entropie, qu'aucun mécanisme identifié ne produit, donnerait un cœur de r_p ≈ 30–40 kpc.
  - De mémoire, non vérifié : les simulations de matière sombre fluide (Moore et al. 2000, Yoshida et al. 2000) ne trouvaient pas de cœur.
  - L'estimation de E, fondée sur une sphère isotherme supposée, était trop optimiste.

## Lecture
- **Un résultat positif à garder :** une région de densité supérieure à ρ_sat, fixée par a0 et σ*, a la taille des cœurs d'amas. C'est une indication que la bonne théorie devrait rendre le centre dense des amas polarisable.
- **La saturation ne peut pas s'obtenir par une règle ajoutée,** et elle ne fait pas de cœur à elle seule. Un cœur demande en plus :
  - une charge qui ne se condense pas ;
  - une source d'entropie centrale (thermostat).
- **Note de réflexion envoyée à l'auteur :** « La saturation au-delà de a0 » (voies A, B, C). La vérification V montre que la voie C (rotors) donne une barrière, pas un plafond : il faudrait des rotors dont la réponse sature à champ fini.
