# 1222 — PROTOCOLE : Ginzburg–Landau de la GKR. La paire de rotors comme paire de Cooper ; trois lectures

Écrit le 19 décembre 2026, avant tout calcul. Idée de l'auteur : les six rotors seraient une paire de Cooper ; pousser l'analogie pour compléter l'action et trouver les ingrédients qui manquent, en particulier pour la paroi des domaines. « C'est le bon modèle qui nous dira ce qu'est réellement cette paire. » Consigne : « ramène des pépites ».

**Analytique d'abord ; le numérique ne sert qu'à vérifier.** Niveau visé : la phénoménologie de Ginzburg–Landau (GL), universelle des deux côtés du passage BCS–BEC. La version microscopique BCS est déjà fermée par 1188 (constituants ~meV exclus ; paires serrées, côté BEC).

## Point de départ
- Paroi (1215–1221) : au-delà de r_ex, la paroi est tirée vers l'intérieur. Déficit ≥ 1,6–1,8 Π₀ en paroi large, 13–17 Π₀ à R_h ≈ 230–300 kpc, 55–76 Π₀ en paroi mince (Voie lactée, r_ex ≈ 180 kpc). Π₀ = 3,45e-15 J/m³ ; ℓ = √(K_u/Π₀) = 349 kpc. Toutes les voies internes, dissipatives et d'ancrage sont fermées.
- Énergie radiale (1216) : e = K_u u′²/2 + Π(λ) − λσ*²ρ + [λ𝒱(q) − (1−λ)²q²/2 − g_b q]/4πG ; Π(λ) = Π₀λ/(1+λ) ; λ = sin²(πu/2), u réel.
- Analogie : dans un supraconducteur, l'interface S/N n'est en équilibre qu'au champ critique H_c (énergie de condensation = coût du champ). Le type I cède au-delà de H_c ; le type II garde le condensat jusqu'à H_c2 par un état mixte (vortex d'Abrikosov). Le type est fixé par le signe de l'énergie de surface de la paroi, donc par κ_GL = λ_L/ξ (seuil 1/√2). L'action GKR actuelle, à paramètre d'ordre réel, ne peut pas avoir de vortex.
- Éléments déjà présents : la charge nette exige des phases complexes (1188, 751 : Ψ réel exclu) ; le modèle de jauge v27 (charge au trio A, flux au trio B, un U(1)) ; la loi de Gauss du soutien (1200) ; l'étiquette de domaine (décision de l'auteur) ; la sélection par V_∞, où la dispersion joue le rôle d'une température.

## Trois lectures, mêmes tests
- **A — la paire, c'est le vide polarisé.** u devient le module d'un paramètre d'ordre complexe Φ = f e^{iθ} ; q, ou son potentiel, est le champ de jauge.
- **B — la paire, c'est la charge.** Ψ de la charge porte la phase ; le domaine u reste séparé.
- **C — les deux ne font qu'un.** λ est fonction de |Ψ|² ; la frontière du domaine est celle de la condensation. Difficulté connue : 1216 [D], le coût vient du champ de tout le halo, pas de la charge locale. C ne survit que si le couplage de jauge change ce bilan.

## Questions
- **Q1 (D)** — Pour chaque lecture, écrire la fonctionnelle sous forme GL (terme de condensation, gradient, couplage de jauge, énergie du champ). Identifier ξ, λ_L, κ_GL, le champ critique q_c (relié à r_ex) et le dictionnaire GL ↔ GKR. Dire honnêtement où le dictionnaire casse : un supraconducteur expulse le champ, le domaine GKR le porte (susceptibilité 4πG) ; refaire les signes.
- **Q2 (D, Ca) — test d'arrêt.** Signe de l'énergie de surface de la paroi : type I ou type II, pour chaque lecture. Si c'est I partout : verdict NON, et c'est fini.
- **Q3 (D, Ca)** — Pour toute lecture de type II (ou à énergie de surface négative) : H_c1, H_c2 ; énergie et étendue d'une couronne mixte au bord ; tient-elle la paroi, c'est-à-dire comble-t-elle le déficit ≥ 1,6 Π₀ ? Lien avec 1219 : le terme de bord G < 0 de 1219 ressemblait à une énergie de surface négative ; ce terme découle-t-il naturellement de GL ?
- **Q4 (contrôles)** — loi intérieure et 4πG (le postulat U''_pol(0) = 4πG doit rester) ; fond cosmique ; sélection (naissance des naines, frontière des groupes ; la forme H_c(T) ≈ H_c(0)(1 − T²/T_c²) avec T ↔ σ² se retrouve-t-elle ?) ; principe d'équivalence (la charge polarisée tombe librement) ; causalité (aucune vitesse > c) ; Lyman-α si une échelle nouvelle apparaît.
- **Q5 (rotors)** — La paire de trios (singulets Sp(4) ≅ Spin(5), forme Ω = J, 1187–1188) et le modèle de jauge fournissent-ils la phase et le couplage, sans rien poser à la main ? Quelle est la charge e* (2 ?), le quantum de flux, et que vaut-il en unités galactiques ?
- **Q6 (prédictions)** — Ce que chaque lecture survivante prédit et que les observations pourraient trancher : lentilles au-delà de r_ex (A) ; moment angulaire, cœurs, vortex (B) ; lien entre dispersion et taille des domaines (C).
- **Pépites** — Relever toute relation exacte, tout nombre sans paramètre, toute identité structurelle inattendue, avec son statut et sans l'enjoliver.

## Critères (fixés maintenant)
- C1 : la fonctionnelle GL et le dictionnaire sont écrits pour A, B et C (OUI/NON).
- C2 : une lecture au moins a une énergie de surface négative, ou un état mixte, qui comble le déficit de paroi (OUI/NON).
- C3 : cette lecture passe les contrôles de Q4 (OUI/NON).
- C4 : la phase et le couplage viennent des rotors sans ajout à la main (OUI/NON/PARTIEL).
- Verdict favorable seulement si C2 et C3 sont OUI pour une même lecture. Une pépite sans verdict favorable reste une pépite, pas une solution.

## V
Agent indépendant, code propre, ne lit jamais E/. Pas d'E séparé (temps limité) : le rapport de V tient lieu d'analyse, relu par E avant le bilan.
