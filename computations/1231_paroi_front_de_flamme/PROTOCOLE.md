# 1231 — PROTOCOLE : le front de flamme (une paroi tenue par la charge qui arrive)

Écrit le 19 décembre 2026, avant tout calcul. Accord de l'auteur : « tout feu tout flamme ! ». Référence : v27 du 19 déc. (`V/gkr_v27_ref.tex`). **Analytique d'abord.** Interdit : « poser la paroi » (fixer sa position à la main). Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage ».

## Contexte
- Lemme de signe (1230) [D] : un terme φ(λ, r) n'agit sur la paroi que par ∫∂_λφ |λ′| dr ; seul un gain d'activation sur la paroi peut la pousser. La chaleur latente −σ*²ρλ est un tel gain, mais elle s'élimine du bilan quand la charge est en équilibre statique (« Résultat de structure » : la chaleur latente, et toute fonction de la charge étiquetée, s'élimine).
- Déficit à couvrir pour la Voie lactée : ≥ 0,9–1,3 Π₀ (paroi large), 12–17 Π₀ (paroi vers 230–300 kpc), 54–76 Π₀ (paroi mince) ; exigence observationnelle : paroi tenue vers 300–550 kpc pendant des Gyr (1230, piste C).
- Hypothèse d'E : une charge **qui arrive** (accrétion depuis la toile) n'est pas en équilibre statique. En traversant la paroi, elle reçoit σ*²∇λ vers l'intérieur et emporte cet élan ; la paroi reçoit la réaction vers l'extérieur, comme une flamme de bec Bunsen tenue par le gaz frais. Estimation grossière d'E (NFW, c = 10, M₂₀₀c = 1,2×10¹² M☉, toute la densité locale comptée) : σ*²ρ ≈ 5 Π₀ à 220 kpc, 0,9 Π₀ à 400 kpc, 0,3 Π₀ à 550 kpc. Seule la part en chute compte réellement.
- **Obstacle connu** (v27, « Charge chaude ou tiède ») : la charge accrétée après la polarisation (75–99 % de l'inventaire) reçoit 0,8–1 σ*² à la paroi, d'où τ ≈ 2 à 30 à l'extérieur, et aucun puits admissible n'évacue cette énergie ; la loi demande τ < 0,03. La poussée sur la paroi et l'échauffement de la charge sont deux faces du même échange.

## Questions
1. **Mécanisme [D].** Écrire, depuis l'action (charge en écoulement potentiel ou poussière, potentiel −σ*²λ, champ d'état u statique), le bilan d'une paroi stationnaire traversée par un flux de charge stationnaire (symétrie sphérique, puis plane). Le gain ∫σ*²ρ|λ′| survit-il quand ρ et v à la paroi sont fixés par le flux et non par l'hydrostatique ? Où va l'impulsion (charge accumulée au centre, autogravité) ? Dire exactement ce qui pousse la paroi et quel est le bilan d'énergie.
2. **Ordres de grandeur [N, C].** Densité et vitesse de la charge en chute autour de la Voie lactée aujourd'hui (taux d'accrétion de type Fakhouri et al. 2010, profil au-delà du splashback, effondrement sphérique) ; poussée effective en Π₀ à 220, 300, 400, 550 kpc ; comparaison au déficit. Où la paroi se stabiliserait-elle, et est-ce au-delà de r_ex et vers 300–550 kpc ?
3. **Stabilité [D].** Si la paroi avance, la poussée baisse-t-elle plus vite que la tension (équilibre stable) ? Temps de réponse.
4. **L'obstacle thermique.** La charge qui pousse la paroi reçoit σ*² par unité de masse. Peut-elle encore atteindre la loi (τ < 0,03) ? Toute l'énergie doit-elle aller dans la charge, ou une partie peut-elle aller dans le champ d'état ou dans le mouvement de la paroi ? Si l'échauffement est inévitable, la piste est fermée : le dire franchement.
5. **Ce qui ne doit pas casser.** Fond (aucun flux convergent : rien ne change ?) ; non-percolation le long des filaments, qui reçoivent eux aussi de la matière ; naines (V_∞, faible accrétion) ; bascule galaxies/groupes ; règle d'étiquetage de la charge accrétée (question ouverte de la v27 : une charge d'une autre étiquette lit-elle l'activité de l'hôte ?).
6. **Prédictions.** Dépendance à l'environnement (galaxies de vides, taux d'accrétion), évolution future (l'accrétion s'éteint dans l'ère de Λ), éventuelle signature en lentille.

## Critères
Verdict par question ; statuts [D]/[N]/[C]/[Ca]/[I]/[O]/[P] ; chiffres vérifiés numériquement. Verdict global : marche / marche sous conditions / échoue, avec la raison. Ne rien forcer.

## V
Agent indépendant, code propre dans V/, ne lit jamais E/. Temps limité : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
