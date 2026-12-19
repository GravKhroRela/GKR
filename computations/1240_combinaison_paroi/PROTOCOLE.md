# 1240 — PROTOCOLE : la combinaison qui pourrait tenir la paroi (K_u réduit + activité conservée + source d'activité)

Écrit le 19 décembre 2026, avant tout calcul. Mandat de l'auteur : « fais tout et trouve une solution ». Références : v27 (`V/gkr_v27_ref.tex`) ; rapports 1234 (voie C, activité conservée), 1237 (K_u peut descendre à ~0,2 K_u,v27), 1239 (source d'activité, budget de chaleur d'accrétion) (`V/ref_V_*.md`). Vocabulaire : « charge temporelle » / « la charge » ; jamais « matière noire/sombre », « énergie sombre », « écrantage ». Interdit : « poser la paroi ».

## Contexte
- 1237 : le tri des naines se fait par l'environnement ; K_u ≳ 0,19–0,21 K_u,v27 (fixé par la marge du Grand Nuage, reprise de 1106, non recalculée) ; ℓ ≈ 150–160 kpc.
- 1234 + 1237 : avec une activité conservée (multiplicateur μ ≤ 0,96 Π₀) et k = K_u/K_u,v27 = 0,2, le plus petit domaine tenu est ~195 kpc ; la Voie lactée tient, loi intacte, dès R_h ≈ 400 kpc ; l'activité de naissance manque d'un facteur 1,6 (Voie lactée) et 8–30 (naines).
- 1239 : pas de source d'activité par Andreev ; même toute la chaleur d'accrétion suffit à peine à k = 1.

## Questions
1. **Recalculer la marge du Grand Nuage [N]** (le K_u minimal en dépend) : rayon de Jacobi, profil de charge, seuil de Hardy avec troncature ; bornes sur k en fonction du bord du satellite (1 ou 2 rayons de Jacobi) ; Leo I et Leo II dans le domaine de l'hôte.
2. **L'activité conservée écrite dans l'action [D, P].** Forme minimale (charge de Noether d'activité par domaine, ou contrainte globale avec multiplicateur μ_k), ce qui est posé, compatibilité avec la dynamique de u (Klein–Gordon), avec le théorème gyrotrope de 1227 (μ = 2s_B φ̇), avec les étiquettes N_k (l'activité peut-elle être l'étiquette elle-même ou lui être liée ?).
3. **Source d'activité à k = 0,2 [D, Ca].** Refaire le budget :
   - activité acquise à la naissance, en tenant compte de ℓ(z) = ℓ₀/E(z) et Π ∝ H(z)² (1229 : sélection autosimilaire ; naissance vers z ≳ 7) : un domaine né tôt et petit garde-t-il assez d'activité, conservée, quand ℓ et la taille d'équilibre grandissent avec le temps ?
   - chaleur d'accrétion (méthode de 1239) ;
   - fusions de domaines (règle 4 : additivité de l'activité ?).
   Le manque (×1,6 Voie lactée, ×8–30 naines) est-il comblé ? Sinon, combien reste-t-il, et pour quelles masses ?
4. **Cohérence d'ensemble [D, N, C].** Avec k = 0,2 et la voie C : loi intacte jusqu'à r_ex ; fond non polarisable ; non-percolation (borne basse de α) ; triplet ; bascule galaxies/groupes ; naines isolées et satellites ; lentilles sous 300 kpc ; pépites à réécrire (σ*⁴/4πGK_u : 11 → 56) ; Aquarius et CVnIdwA (polarisées dans les données).
5. **Prédictions.** Taille des domaines en fonction de la masse et de l'histoire ; bord de la loi en lentille ; dépendance en z ; ce qui distinguerait cette solution.
6. **Synthèse franche** : la combinaison tient-elle la paroi sans casser le reste ? Ce qui reste posé (voie C, valeur de K_u) ; forme LaTeX pour la v27 si oui ; sinon, le manque exact.

Critères : verdict par question ; statuts ; chiffres vérifiés ; références vérifiées en ligne. Ne rien forcer.
V : agent indépendant, code dans V/, ne lit jamais E/.
