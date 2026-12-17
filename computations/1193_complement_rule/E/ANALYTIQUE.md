# 1193 — E : la règle du complément contre les observations

17 décembre 2026. Codes : e1193.py (SPARC, sortie e1193_sparc.csv), e1193_q2q4.py. Règle [P] : g = g_b + max(p⋆(g_b), g_c). Charge de référence : NFW, Moster 2013 + Dutton & Macciò 2014, dilution D.

## Q1 — SPARC (153 galaxies, Q ≤ 2, i ≥ 30°, Υ 0,5 / 0,7) [N]
Contrôle : χ²/N médian de la loi = 10,9 (1118 : 10,9–11,4).

| D | galaxies à ≤ 5 % de la loi en tout point | écart max médian (q75 / q90) | Δχ²/N médian (q75) | écart au dernier point, médian (q90) |
|---|---|---|---|---|
| 1 | 20 % | 19 % (45 / 76 %) | 0,86 (10,9) | 1,4 % (39 %) |
| 1,5 | 57 % | 1,2 % (21 / 45 %) | 0,00 (0,28) | 0 (15 %) |
| 2 | 72 % | 0 (7,5 / 27 %) | 0 (0) | 0 (2 %) |
| 3 | 88 % | 0 (0 / 6,4 %) | 0 (0) | 0 (0) |

- Dilution minimale par galaxie : quantiles 10 / 25 / 50 / 75 / 90 % = 0,90 / 1,06 / **1,36** / 2,11 / 3,10.
- Par masse stellaire : log M* 6–8,5 : D médian 1,64 ; 8,5–9,5 : 1,36 ; 9,5–10,5 : 0,93 ; 10,5–12 : 1,44.
- Queue (D > 3,5) : naines riches en gaz (DDO 064 : 8,3 ; UGC 7577 : 5,0 ; NGC 3109 : 4,8 ; UGCA 444 : 4,4) et spirales massives auxquelles la relation de Moster attribue des halos de groupe (UGC 2487 : M200 = 1,3e14, D = 5,0 ; UGC 2885 : 7e13, 3,6).
- Tully–Fisher (vitesse au dernier point) : décalage moyen +0,039 dex et dispersion ajoutée 0,067 dex pour D = 1 ; +0,016 et 0,043 pour D = 1,5 ; +0,008 et 0,028 pour D = 2. La dispersion intrinsèque observée est ~0,026 dex (Lelli et al. 2019) : il faut D ≳ 2 pour que la règle n'y ajoute pas plus que l'observé.

**C1 : PARTIEL** (D médian 1,36 ≤ 2, mais 10 % des galaxies demandent D > 3).

## Q2 — Où la charge prend le relais [Ca]
Rapport g_c/p⋆ à R500 (D = 1) : 4,5 (M200 = 1e10) ; 2,5 (3e10) ; 1,4 (1e11) ; 0,95 (3e11) ; 1,10 (1e12) ; 1,76 (3e12) ; 1,21 (1e13) ; 1,42 (3e13) ; 1,65 (1e14) ; 1,91 (3e14) ; 2,17 (1e15). La charge dépasse le supplément dès le centre dans la plupart des cas.
- **Amas** : la charge l'emporte partout, la règle se réduit à ΛCDM ; la masse totale est celle de ΛCDM, donc celle qu'on observe si la fraction de gaz est cosmique (pas de « résidu » à régler à part). Avec la fraction de gaz posée (0,065 à 1e13, 0,12 à 1e15, ×0,7–1,3), la charge excède le supplément de 2–8 fois la masse de gaz à R500 ; la comparaison directe avec les chiffres de la carte cible (0,41–0,53 de la masse « MOND ») dépend des définitions et n'est pas tranchée ici.
- **Galaxies** : sans dilution, la charge domine déjà le supplément dans les naines (×1,4–4,5) et l'égale dans les galaxies de type Voie lactée. Avec D ≈ 1,5–2, les galaxies de 3e11–1e12 passent sous la loi ; les naines restent au-dessus à R500 (au-delà des points observés).

**C2 : NON** au sens du critère (avec D = 1, la charge domine dans des galaxies isolées) ; la règle demande une charge moins concentrée en galaxies qu'en amas, d'autant plus que la masse est faible.

## Q3 — Grandes échelles [D, Ca]
Régime linéaire, g_i = (3/2) Ω_i(z) H(z)² δ_i / k :
- **Aujourd'hui** (δ ~ 1 à 10 Mpc, 0,1 à 100 Mpc, 5 à 1 Mpc) : g_b/a0 ~ 1e-4 ; appoint/g_c = 15–21. Sans parois, l'appoint dominerait toute la croissance des grandes structures (dynamique de type MOND à grande échelle).
- **Recombinaison** (z = 1090, δ_c = 1e-4–1e-3, δ_b = 3e-5) : appoint/g_c = 0,02–0,21 < 1 ; la règle du maximum ne s'active pas : CMB = ΛCDM.

**C3 : condition, non bloquante si respectée** — l'appoint ne doit agir que dans des domaines liés et bornés (parois, non-percolation, 1189) ; sinon la croissance des structures tardives est celle d'un régime profond, exclue.

## Q4 — Au-delà du halo [Ca]
V_c de 100 à 1000 kpc (100, 200, 300, 450, 600, 800, 1000) :
- M* = 6e10 (M200 = 3,0e12) : sans paroi 242, 226, 211, 193, 179, 174, 174 (loi : 173) ; paroi à 450 kpc : … 179, 166, 155.
- M* = 1e10 (M200 = 3,2e11) : sans paroi 112, 111, … , 111 (loi : 111) ; paroi à 450 kpc : 66, 60, 56 au-delà.

Les lentilles faibles plates jusqu'à ~1 Mpc demandent un domaine d'au moins ~1 Mpc : en tension avec des parois à 450 kpc (1189), compatible avec Q3 si le domaine reste borné à quelques Mpc. **C4 : la règle donne une vitesse plate jusqu'à 1 Mpc seulement si le domaine dépasse 1 Mpc.**

## Q5 — Formation [I, O]
Dans la zone de l'appoint, la gravité propre de la charge ne s'ajoute pas au champ (elle est remplacée par la loi). Or c'est l'autogravité qui concentre les halos de ΛCDM. Sens de l'effet attendu : une charge accrétée dans une galaxie se rassemble dans un potentiel fixé par les baryons (la loi), plus faible que celui de ΛCDM là où g_c > p⋆ ; elle devrait donc être **moins concentrée** que dans ΛCDM, ce que demandent Q1 et Q2. Dans les amas, la charge domine dès le départ : pas d'effet, concentration de ΛCDM. C'est un argument de signe, à quantifier (effondrement sphérique dans le champ de la règle).

## Verdict E
La règle passe les tests cosmologiques par construction (CMB, amas, Boulet) sous condition de domaines bornés, et rend la loi dans les galaxies si la charge y est ~1,4 fois (médiane) à 2 fois moins concentrée que dans ΛCDM ; Tully–Fisher demande D ≳ 2. Dans 10 % des galaxies (naines riches en gaz, spirales très massives), la dilution exigée dépasse 3. La formation (Q5) va dans le bon sens mais n'est pas calculée. Tension nouvelle : domaine ≥ 1 Mpc (lentilles) contre parois à 450 kpc.

## Ce que ce dossier ne doit pas affirmer
- Que la règle est dérivée : elle est posée.
- Que la dilution est expliquée : Q5 ne donne qu'un signe.
- Que les spirales massives sont un échec de la règle plutôt que de la relation de Moster à haute masse (relations différentes pour les spirales non testées).
- Que le résidu des amas est reproduit quantitativement.
- Que les lentilles faibles sont confrontées en détail (comparaison qualitative).
