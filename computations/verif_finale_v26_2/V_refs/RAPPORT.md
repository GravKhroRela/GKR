# Vérification finale des références — `gkr_v26_2.tex`

Vérificateur indépendant (références). L'article n'a pas été modifié.
Date : 2026-12-11. Le fichier a été relu à 17:46 UTC ; la bibliographie était inchangée depuis le début de la vérification.

## Méthode

- 74 `\bibitem`, toutes citées ; aucune clé citée n'est absente de la bibliographie.
- **Métadonnées** (auteurs, titre, revue, volume, page ou numéro d'article, année, DOI) : vérifiées pour les 74 entrées par l'API Crossref, soit par DOI, soit par recherche bibliographique avec contrôle manuel du meilleur résultat.
- **Identifiants arXiv** : les 21 identifiants ont été contrôlés par l'API arXiv. Tous renvoient au bon article.
- **Affirmations** : contrôlées au niveau du résumé pour les 15 références prioritaires et la plupart des autres. Pour quelques points précis, le texte intégral a été lu :
  - Read et al. 2019, tableau 1 et §5 ;
  - Chae et al. 2020, §3.2 et erratum ;
  - Gupta et al. 2021, §6 ;
  - la revue « Gravity experiments with radio pulsars » (arXiv:2407.16540, §5.4.1).
- Fichiers de travail : `data/` (sorties Crossref et arXiv, contextes de citation) et `dl/` (PDF téléchargés).

**Résultat global : aucune référence inexistante ni attribuée au mauvais article.** Il y a 1 problème Grave (affirmation contredite par la source citée), 4 Moyens et 8 Mineurs.

---

## GRAVE

### G1 — `chae2020` / `chae2021` : affirmation contredite par la source (l. 260)

Texte actuel :

```
\paragraph{Effet du champ extérieur \st{C}.} Ajusté globalement sur SPARC, le paramètre de Chae et al.~\cite{chae2020} vaut $e = 0{,}007 \pm 0{,}007$, et les valeurs individuelles ne dépendent pas de l'environnement~\cite{chae2021}~: c'est compatible avec la réponse newtonienne de la théorie.
```

Ce que disent les sources :

- **Chae et al. 2020** (ApJ 904, 51, §3.2) : sur 153 galaxies SPARC, ils trouvent une valeur médiane *e* = 0,052 ± 0,011, soit une détection d'environ 5σ, plus des détections individuelles à 8–11σ. Leur erratum (ApJ 910, 81, 2021) ne change pas les conclusions. La valeur 0,007 ± 0,007 n'est donc pas celle de Chae et al. Il s'agit au mieux d'un ajustement propre aux auteurs (marqué `\st{C}`), et la phrase ne le dit pas.
- **Chae et al. 2021** (ApJ 921, 104), résumé : « striking contrast in the fitted e_N values for galaxies in underdense versus overdense regions … a factor of two larger ». Les valeurs ajustées s'accordent avec les estimations indépendantes tirées de l'environnement. C'est **exactement l'inverse** de « les valeurs individuelles ne dépendent pas de l'environnement ».

Correction proposée (à ajuster selon ce que le calcul des auteurs représente réellement) :

```
\paragraph{Effet du champ extérieur \st{C}.} Chae et al. rapportent une détection statistique de l'effet du champ extérieur sur SPARC ($e = 0{,}052 \pm 0{,}011$ en médiane)~\cite{chae2020}, corrélée à l'environnement à grande échelle~\cite{chae2021}. Ajusté globalement sur SPARC avec la loi de la théorie, le même paramètre vaut $e = 0{,}007 \pm 0{,}007$~: c'est compatible avec la réponse newtonienne de la théorie, mais en tension avec ces détections.
```

Si l'ajustement à 0,007 utilise la loi de la théorie, il faut l'écrire explicitement. Dans tous les cas, la mention « ne dépendent pas de l'environnement » attribuée à `chae2021` doit disparaître.

---

## MOYEN

### M1 — `shao2012` (+ `will2014`, `gupta2021`) : borne sur α̂₁ dépassée (l. 231 et l. 73)

Texte actuel (l. 231) :

```
$\alpha_1 = -4\alpha = -(1{,}2$--$2{,}4)\times10^{-5}$ pour $\alpha = 3$--$6\times10^{-6}$, dans l'intervalle permis par les pulsars binaires, $-3{,}5\times10^{-5} < \hat\alpha_1 < 3{,}3\times10^{-5}$~\cite{shao2012, will2014} \st{D, C}.
```

**La référence elle-même est exacte.** Shao & Wex 2012 donnent α̂₁ = −0,4 (+3,7 / −3,1) × 10⁻⁵ à 95 % de confiance, soit exactement l'intervalle cité.

Le problème est que cette borne a été resserrée depuis. Liu et al. 2020 (PSR J1909−3744, 15 ans de chronométrage) obtiennent |α̂₁| < 2,1 × 10⁻⁵ à 95 %. C'est la borne retenue par la revue de référence (arXiv:2407.16540, éq. 61). Avec α₁ = −4α, cela impose α < 5,3 × 10⁻⁶. **La valeur α = 6 × 10⁻⁶, extrémité haute de la fenêtre de l'article, est donc exclue.**

Par ailleurs, `gupta2021` (l. 73, « bornent α < 6×10⁻⁶ ») donne en réalité une borne à 95 % de −2,4 × 10⁻⁵ sur α₁ (§6), et cela pour la théorie d'Einstein-æther. Le passage à α < 6 × 10⁻⁶ est une transposition faite par les auteurs via α₁ = −4α (voir m7).

Bibitem à ajouter (métadonnées vérifiées sur Crossref) :

```
\bibitem{liu2020} K.~Liu, L.~Guillemot, A.~G. Istrate, L.~Shao, T.~M. Tauris et al., \emph{A revisit of PSR J1909$-$3744 with 15-yr high-precision timing}, MNRAS \textbf{499}, 2276 (2020), doi:10.1093/mnras/staa2993.
```

Texte corrigé proposé :

```
$\alpha_1 = -4\alpha = -(1{,}2$--$2{,}4)\times10^{-5}$ pour $\alpha = 3$--$6\times10^{-6}$~; les pulsars binaires donnent $-3{,}5\times10^{-5} < \hat\alpha_1 < 3{,}3\times10^{-5}$~\cite{shao2012, will2014}, resserré à $|\hat\alpha_1| < 2{,}1\times10^{-5}$~\cite{liu2020}, soit $\alpha < 5\times10^{-6}$ \st{D, C}.
```

La fenêtre de α (tableau « Fenêtre de α », l. 73 et suivantes) devrait être mise à jour de la même manière. Si la valeur de référence α = 6 × 10⁻⁶ est structurante, ce point remonte au niveau Grave.

### M2 — `milgrom2001` : le DOI pointe vers un autre article

Texte actuel :

```
\bibitem{milgrom2001} M.~Milgrom, \emph{The shape of dark matter haloes of disc galaxies according to MOND}, MNRAS \textbf{326}, 1261 (2001), doi:10.1046/j.1365-8711.2001.04665.x.
```

Le DOI 10.1046/j.1365-8711.2001.04665.x correspond à Aburihan et al., « Protostellar evolution during time-dependent anisotropic collapse », MNRAS 326, 1217. Le bon DOI est 10.1046/j.1365-8711.2001.04653.x. Le titre officiel met aussi des guillemets autour de 'dark matter'.

Texte corrigé :

```
\bibitem{milgrom2001} M.~Milgrom, \emph{The shape of ``dark matter'' haloes of disc galaxies according to MOND}, MNRAS \textbf{326}, 1261 (2001), doi:10.1046/j.1365-8711.2001.04653.x.
```

### M3 — `read2019` : « sept sphéroïdes à formation stellaire brève » ne correspond pas à la source (l. 258)

Texte actuel :

```
Sans paramètre ajusté (masses d'avant la chute de Read et al.~\cite{read2019}), elle reproduit la densité mesurée à $150\,\mathrm{pc}$ des sept sphéroïdes à formation stellaire brève à $0{,}17$~dex près
```

L'échantillon de Read et al. 2019 compte 8 sphéroïdes. Les sept retenus ici sont tous sauf Fornax : Draco, UMi, Sculptor, Sextans, Leo I, Leo II et Carina, comme le confirme la l. 213. Or Read et al. (tableau 1 et §5) donnent des temps d'arrêt de formation stellaire t_trunc = 2,8 Gyr pour Carina et 3,1 Gyr pour Leo I. Ils les classent parmi les naines à formation stellaire étendue (moins de 3 Gyr) ou intermédiaire (3 à 6 Gyr), et écrivent : « Carina … has formed stars for nearly a full Hubble time ». Seules Draco, UMi, Sculptor, Sextans et Leo II ont t_trunc > 6 Gyr.

Les données utilisées (ρ_DM à 150 pc et M₂₀₀ avant la chute) sont bien dans Read et al. Seule l'étiquette est fausse.

Texte corrigé proposé :

```
Sans paramètre ajusté (masses d'avant la chute de Read et al.~\cite{read2019}), elle reproduit la densité mesurée à $150\,\mathrm{pc}$ des sept sphéroïdes autres que Fornax à $0{,}17$~dex près
```

Si l'on veut garder l'argument fondé sur l'histoire de formation stellaire, il faut écrire : « des cinq sphéroïdes à formation stellaire brève (Draco, UMi, Sculptor, Sextans, Leo II), ainsi que de Carina et Leo I ». Dans ce cas, il faut vérifier que les 0,17 dex tiennent sur ces sous-ensembles.

### M4 — `bregman2022` : erratum publié qui double la masse de gaz (l. 464)

Texte actuel :

```
\bibitem{bregman2022} J.~N. Bregman et al., \emph{Hot extended galaxy halos around local $L^*$ galaxies from Sunyaev--Zeldovich measurements}, ApJ \textbf{928}, 14 (2022), arXiv:2107.14281.
```

Les métadonnées sont exactes. Mais un erratum est paru (ApJ 975, 299, 2024) : les valeurs de *y* ont été mal extraites. *Y*(R_vir) est multiplié par 1,90. La masse de gaz chaud passe à 1,86 ± 0,69 × 10¹¹ M☉ à R_vir (contre 9,8 ± 2,8 × 10¹⁰ M☉ à 250 kpc dans l'article original). La fraction de baryons totale devient 0,84 ± 0,22.

L'article utilise « le gaz chaud, 0,9 à 1,7 M_b » pour l'inventaire des lentilles faibles. **Il faut vérifier que l'inventaire tient compte de l'erratum**, ce qui n'a pas pu être fait ici faute d'accès aux dossiers de calcul. Il faut aussi citer l'erratum.

Texte corrigé :

```
\bibitem{bregman2022} J.~N. Bregman et al., \emph{Hot extended galaxy halos around local $L^*$ galaxies from Sunyaev--Zeldovich measurements}, ApJ \textbf{928}, 14 (2022), arXiv:2107.14281~; erratum ApJ \textbf{975}, 299 (2024).
```

---

## MINEUR

### m1 — `cookson2026` : l'article est maintenant publié

Texte actuel :

```
\bibitem{cookson2026} S.~A. Cookson, I.~Banik, K.~El-Badry et al., \emph{A quality framework for testing gravity with wide binaries: no evidence for MOND}, arXiv:2602.24035 (2026).
```

Texte corrigé :

```
\bibitem{cookson2026} S.~A. Cookson, I.~Banik, K.~El-Badry et al., \emph{A quality framework for testing gravity with wide binaries: no evidence for MOND}, Mon.\ Not.\ R.\ Astron.\ Soc.\ \textbf{547}, stag342 (2026), arXiv:2602.24035.
```

L'affirmation est appuyée (résumé) : pas d'excès de 20 % ; le cas newtonien est jusqu'à 1500 fois plus probable.

### m2 — `chae2025` : l'article est maintenant publié

Texte actuel :

```
\bibitem{chae2025} K.-H. Chae, \emph{Low-acceleration gravitational anomaly from Bayesian 3D modeling of wide binary orbits: methodology and results with Gaia DR3}, arXiv:2502.09373 (2025).
```

Texte corrigé :

```
\bibitem{chae2025} K.-H. Chae, \emph{Low-acceleration gravitational anomaly from Bayesian 3D modeling of wide binary orbits: methodology and results with Gaia Data Release 3}, Astrophys.\ J.\ \textbf{985}, 210 (2025), arXiv:2502.09373.
```

### m3 — `chae2025` : préciser sur quoi porte l'« excès d'environ 20 % » (l. 231)

Chae trouve Γ = 0,063 ± 0,015 (soit γ_g = G_eff/G_N = 1,34) dans le régime MOND+transition, et Γ = 0,085 ± 0,040 (γ_g = 1,48) dans le régime MOND. Cela fait un excès de 16 à 22 % **en vitesse**, mais de 34 à 48 % en G_eff.

Texte actuel : `contrairement à l'excès d'environ $20\,\%$ rapporté par Chae~\cite{chae2025}`

Texte corrigé : `contrairement à l'excès de vitesse d'environ $20\,\%$ rapporté par Chae~\cite{chae2025}`

### m4 — `kallivayalil2013` : titre tronqué

Texte actuel :

```
\bibitem{kallivayalil2013} N. Kallivayalil, R. P. van der Marel, G. Besla, J. Anderson, C. Alcock, \emph{Third-epoch Magellanic Cloud proper motions. I}, ApJ \textbf{764}, 161 (2013).
```

Texte corrigé :

```
\bibitem{kallivayalil2013} N. Kallivayalil, R. P. van der Marel, G. Besla, J. Anderson, C. Alcock, \emph{Third-epoch Magellanic Cloud proper motions. I. Hubble Space Telescope/WFC3 data and orbit implications}, ApJ \textbf{764}, 161 (2013).
```

### m5 — `banik2024` : une correction a été publiée (information)

Les métadonnées sont exactes. MNRAS 527 est le numéro de janvier 2024 ; Crossref date la mise en ligne de 2023. Une « Correction to: Strong constraints… » est parue (MNRAS 553, stag1883, octobre 2026). Son contenu n'a pas pu être lu. La version arXiv v4 maintient l'exclusion de MOND à 16σ, ce qui appuie l'affirmation de l'article.

Ajout facultatif : `~; correction MNRAS \textbf{553}, stag1883 (2026)`.

### m6 — `chae2020` : erratum (information)

Un erratum est paru (ApJ 910, 81, 2021, d'après Crossref). Il est sans effet sur les conclusions. Ajout facultatif : `~; erratum ApJ \textbf{910}, 81 (2021)`.

### m7 — `gupta2021` : borne obtenue pour Einstein-æther

L'article de Gupta et al. porte sur la théorie d'Einstein-æther. La borne citée est α₁ > −2,4 × 10⁻⁵ à 95 % (binaires et système triple, §6). Le passage à « α < 6×10⁻⁶ » via α₁ = −4α est fait par les auteurs, et la formulation devrait le signaler.

Texte actuel (l. 73) : `Les pulsars binaires bornent $\alpha < 6\times10^{-6}$~\cite{gupta2021}`

Texte proposé : `Les pulsars binaires bornent $\alpha_1 > -2{,}4\times10^{-5}$~\cite{gupta2021}, soit $\alpha < 6\times10^{-6}$`

Voir aussi M1 pour la borne plus récente.

### m8 — `mistele2024` / `mistele2024b` : identifiants arXiv absents

Ajout facultatif, pour homogénéiser avec les autres entrées : `arXiv:2310.15248` pour `mistele2024` et `arXiv:2406.09685` pour `mistele2024b`. Les métadonnées sont exactes. Les affirmations sont appuyées par les résumés : la déprojection est qualifiée d'« exacte » dans le résumé de 2310.15248, et les vitesses plates jusqu'à 1 Mpc, binnées par masse, figurent dans celui de 2406.09685.

---

## Références prioritaires : vérification au cas par cas

| Clé | Métadonnées | Affirmation dans le texte | Verdict |
|---|---|---|---|
| shao2012 | exactes (CQG 29, 215018 ; arXiv:1209.4503) | intervalle −3,5/+3,3 × 10⁻⁵ exact (résumé) | OK, mais borne dépassée : **M1** |
| banik2024 | exactes (MNRAS 527, 4573–4615 ; DOI correct) | binaires larges newtoniennes, MOND exclu à 16σ (résumé) | OK (m5) |
| cookson2026 | existe ; publié depuis | aucune preuve pour MOND (résumé) | **m1** |
| chae2025 | existe ; publié depuis | anomalie de 16 à 22 % en vitesse (résumé) | **m2, m3** |
| read2019 | exactes (MNRAS 484, 1401) | masses avant la chute et ρ(150 pc) : oui. Étiquette « formation stellaire brève » pour 7 : non | **M3** |
| kravtsov2018 | exactes (Astron. Lett. 44, 8–34) | relation masse stellaire–masse de halo (résumé) | OK |
| mistele2024 | exactes (JCAP 04 (2024) 020) | déprojection « exacte » (résumé de 2310.15248) | OK (m8) |
| mistele2024b | exactes (ApJL 969, L3) | vitesses circulaires de KiDS par lentille faible, binnées par masse (résumé) | OK (m8) |
| newman2013a | exactes (ApJ 765, 24) | pente totale 1,16 ± 0,05 sur r/r₂₀₀ = 0,003–0,03 (résumé) | OK |
| newman2013b | exactes (ApJ 765, 25) | pente sombre β = 0,50 ± 0,10 (résumé) | OK |
| chiba2021 | exactes (MNRAS 500, 4710 ; en ligne fin 2020) | −4,5 ± 1,4 km s⁻¹ kpc⁻¹ Gyr⁻¹ (résumé) | OK |
| freundlich2022 | exactes (A&A 658, A26) | UDG de Coma sur la RAR isolée ; l'effet du champ extérieur dégrade l'accord (résumé) | OK |
| das2023 | exactes (ApJ 951, 125) | gaz circumgalactique par effet SZ thermique (résumé) | OK |
| bregman2022 | exactes | gaz chaud par effet SZ (résumé) | **M4** (erratum) |
| donato2009 | exactes (MNRAS 397, 1169 ; DOI correct) | log(ρ₀r₀) = 2,15 ± 0,2, soit environ 140 M☉ pc⁻² (résumé) | OK |

## Autres références

Les métadonnées sont **exactes** pour toutes les autres entrées : affleck1985, blas2012dm, audren2015, clowe2006, diteodoro2021, diteodoro2023 (vol. 518 = 2023, en ligne en 2022), milgrom2009, dutton2014, gastaldello2007, berezhiani2015, blanchet2007/2008/2011/2024, blas2011ppn, blas2010, brouwer2021, dirac1930, eckert2019, famaey2012, flanagan2023, franchini2021, garfinkle2011, gumrukcuoglu2018, einasto2018, gupta2021, jacobson2010, kovachik2023 (PRD 111, 044042, 2025), lelli2016, li2019, mcgaugh2016, milgrom1983, nestor2023, oman2015, petersen2021, chandra2024 (ApJ 988, 156, 2025), planck2018, ramos2019, sanders2011, skordis2021, will2014, angus2008, chae2020, chae2021, lelli2017, shao2013, irsic2017, rogers2021, oh2011, oh2015, dalfovo1999, genel2015, roshan2021, geron2023, bovy2013, holmberg2004, chae2022.

Affirmations contrôlées sur résumé et trouvées appuyées :

- **petersen2021** : 32 ± 4 km/s par rapport aux traceurs à 40–120 kpc.
- **chandra2024** : environ 40 km/s à 100 kpc.
- **kallivayalil2013** : 321 km/s.
- **einasto2018** : seuil de percolation log P_C = 0,718 pour un lissage de 1 h⁻¹ Mpc, soit environ 5 fois la densité moyenne.
- **li2019** : ρ_s·r_s corrélé à la luminosité, donc non constant.
- **geron2023** : 62 % de barres lentes.
- **roshan2021** : tension entre simulations et barres rapides observées.
- **chae2022**, **diteodoro2021**, **lelli2017**, **flanagan2023**, **kovachik2023** : appuyées.
- **bovy2013** (68 ± 4) et **holmberg2004** (74 ± 6) à 1,1 kpc : valeurs conformes à ces publications de référence ; contrôle sur résumé seulement partiel.

## Décompte

- **Grave : 1** (G1 : chae2020/chae2021, affirmation contredite par la source)
- **Moyen : 4** (M1 : borne α̂₁ dépassée, Liu 2020 exclut α = 6 × 10⁻⁶ ; M2 : mauvais DOI pour milgrom2001 ; M3 : étiquette fausse pour read2019 ; M4 : erratum de bregman2022)
- **Mineur : 8** (m1 à m8)
