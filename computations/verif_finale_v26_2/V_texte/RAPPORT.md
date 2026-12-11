# Vérification finale, texte et nombres : gkr_v26_2.tex

Fichier vérifié : `/home/claude/gkr/article_v26_2/gkr_v26_2.tex` (596 lignes, non modifié).
Les numéros de ligne renvoient à ce fichier. Les lignes 213, 215, 430, 456 et 462 sont très longues : chaque citation donne le passage exact à remplacer.

Bilan : **3 Graves, 10 Moyens, 15 Mineurs.**

---

## 0. Ce qui a été vérifié et est correct

- **Bibliographie** : chaque `\cite` a son `\bibitem`, chaque `\bibitem` est cité, sans doublon (vérifié par script). Toutes les `\ref` ont un `\label`.
- **Règles de la maison** :
  - aucune occurrence de « matière noire apparente », « écrant* », « 16,7 km/s » ou « 0,28 s » ;
  - aucune fréquence ni période de Compton de $m$ (la « période » de la l. 458 est celle d'oscillateurs de 0,1 à 5 Gyr) ;
  - aucun courriel ;
  - aucune vitesse supérieure à $c$ n'est affirmée (l. 121 et 349 sont des contrefactuels écartés ; l. 149 l'exclut) ;
  - les mentions de ΛCDM aux l. 49 et 227 sont factuelles ou de filiation et sont permises.
- **Valeurs recalculées et exactes** :
  - $a_0 = c^2/(5252\,\mathrm{Mpc}\sqrt{24}) = 1{,}132\times10^{-10}$ ;
  - $a_0/4\pi G = 64{,}6$ et $a_0/2\pi G = 129\,M_\odot\,\mathrm{pc^{-2}}$ ;
  - $3a_0/4\pi G \simeq 194$ (« ≃ 190 ») ;
  - $13a_0^2/24\pi G\sigma_*^2 = 7{,}9\times10^6\,M_\odot\,\mathrm{kpc^{-3}}$ ;
  - $V_\infty = (2GK_u/\pi\sigma_*^2)^{1/2} = 16{,}6\,\mathrm{km\,s^{-1}}$ pour $K_u = 4\times10^{29}$ (cohérent avec « ≃ 16,5 ») ;
  - $\sigma/m = 8\pi G^2\kappa^2m^5/\hbar^4 = 1{,}48\times10^{15}\,\mathrm{cm^2\,g^{-1}}$ à 1 eV (l. 261 : 1,5e15) ;
  - $\mathcal U_1(a_0) = 13/6$, $\mathcal U_1'(0{,}8) = 2{,}78$ et $\mathcal U_1'(0{,}9) = 4{,}79$ ;
  - $\sigma_p < 0{,}12\,V_c$ pour $\tau < 0{,}03$ ;
  - seuils $1+\delta$ = 25,1 / 10,0 / 7,9 ;
  - $\alpha_1 = -4\alpha$ ;
  - $1-2\alpha = 0{,}999994$ ;
  - $M_{\mathrm{sc}} \simeq 4\times10^{15}$ GeV ;
  - borne de Poincaré 360 km/s (pour $V_h \simeq 200$ km/s).
- **Nombres répétés et cohérents** :
  - fenêtre de $m$ : ≳ 4e-3 (l. 38, 261, 430), 6e-3–1,2e-2 (l. 38, 80, 430, 508), 3,4–4,5 eV (l. 80, 404), 1,8 eV (l. 404, 215) ;
  - $\sigma_* = 248$ (l. 99, 135, 246, 351, 380) ;
  - $\kappa = 0{,}1$ (l. 101, 136, 242, 261, 444) ;
  - $V_\infty = 16{,}5$ (l. 137, 213) ;
  - fenêtre de $\alpha$ $[3,6]\times10^{-6}$ (l. 73, 133, 347) ;
  - seuils 25,1 / 12,6 / 6,3 (l. 209, 374, 378) ;
  - sélection 1,9 $R_{500}$ / 0,24 $R_{500}$ / 2,5e13 (l. 211, 380) ;
  - dispersion 0,133 dex (l. 38, 235) ;
  - Donato 2,28 (l. 242, 442) ;
  - réflexe 21–25 / 3–12 / 32 ± 4 (l. 254, 262, 462) ;
  - $r_{\mathrm{ex}}$ ≃ 180 kpc pour la Voie lactée (l. 197, 396) ;
  - lentilles : « inventaire double ⇒ jeu égal », $\Delta\chi^2 = +10$ à $+46$, déficits 3–11σ / 12–17σ, résumés en « 3 à 17σ » (l. 244, 452) ;
  - les trois échecs reconnus sont listés de la même façon dans le résumé (l. 38) et dans les questions ouvertes (l. 269).

---

## 1. Problèmes Graves

### G1. l. 430 : l'annexe décrit encore les sphéroïdes comme polarisés et soumis aux collisions de la charge de l'hôte

**Le problème.** Le texte principal dit le contraire :
- l. 213 : « leur charge est une poussière [...] sans collisions avec celle de l'hôte » ;
- l. 215 : « sans soutien ni collisions » ;
- l. 248 : « les sphéroïdes sont des poussières ».

Ce passage contredit aussi la l. 82, qui pose [P] que la cohésion d'un domaine ne lit que sa propre charge, alors qu'il déclare ce point [O].

**Texte actuel** (fin de la l. 430, depuis « Le halo de charge d'un satellite ») :

> Le halo de charge d'un satellite est bien dans cette phase \st{Ca}~: pour les huit sphéroïdes classiques, la chaleur latente dépasse le coût de la charge et la pénalité d'un facteur $\gtrsim 50$ le long de l'orbite, sans fenêtre d'hystérésis, et l'orbite reste dans le domaine de la Voie lactée~; pour le Grand Nuage, le facteur tombe à $3$--$10$ dans ses $9$ premiers kpc. Entre deux domaines polarisables, la forme du contact n'est pas fixée~: si la cohésion d'un domaine ne lit que sa propre charge, la charge d'un satellite ne subit aucune collision avec celle de l'hôte \st{O}~; si le contact est commun, elle les subit. Il s'éteint là où le champ de la charge atteint $a_0$ (cœurs d'amas). Le satellite étant opaque à la charge de l'hôte et l'écoulement supersonique ($V/c_s \sim 300$), la pression dynamique ramène le rayon de décapage vers $r_{1/2}$ et l'érosion continue prend $1$ à $10\,\mathrm{Gyr}$, alors que l'énergie reçue dépasse largement l'énergie de liaison~: les collisions menacent la charge des sphéroïdes \st{Ca}. Le résultat laisse ouvertes deux conséquences d'une charge collisionnelle~: le décapage des halos de charge des satellites et les chocs de charge dans les fusions de galaxies \st{O}.

**Remplacement proposé :**

> Le contact s'éteint là où le champ de la charge atteint $a_0$ (cœurs d'amas). Un satellite entré dans le domaine de son hôte est non polarisable (une seule polarisation par milieu, section~\ref{sec:phases})~: sa charge est une poussière, sans soutien ni collisions propres ($\lambda_s = 0$), et, la cohésion d'un domaine ne lisant que sa propre charge (section~\ref{sec:action}), elle ne subit pas de collisions avec la charge de l'hôte \st{P}. Si le contact était commun aux domaines, l'écoulement supersonique de la charge de l'hôte ($V/c_s \sim 300$) ramènerait le rayon de décapage des sphéroïdes vers $r_{1/2}$ en $1$ à $10\,\mathrm{Gyr}$ \st{Ca}. Restent ouverts les chocs de charge dans les fusions de galaxies \st{O}.

### G2. l. 462 (et l. 460) : le réflexe du Grand Nuage est encore donné comme celui d'un Grand Nuage polarisable

**Le problème.** Le passage conclut par une demande (« Il faudrait une sélection... ») que la l. 215 satisfait déjà. Il contredit les l. 254 et 262, et c'est un vestige d'une branche abandonnée.

**Texte actuel** (l. 462) :

> Pris isolément, son seuil de polarisation ($V_\infty \simeq 28$--$51\,\mathrm{km\,s^{-1}}$) dépasse de loin celui de $K_u$~: il est polarisable, sa charge ne sent pas sa propre gravité, et ses $3{,}3\times10^9\,M_\odot$ de baryons n'en retiennent contre la marée que $1$--$1{,}5\times10^{10}\,M_\odot$ aujourd'hui (rayon de marée $6$--$8\,\mathrm{kpc}$), $2$--$4\times10^{10}$ en moyenne sur sa chute~: le réflexe vaut $2$--$8\,\mathrm{km\,s^{-1}}$, avec ou sans collisions \st{C}. Le rendre non polarisable demanderait un $K_u$ trois à dix fois plus grand, ce que SPARC exclut. Il faudrait une sélection qui rende non polarisable tout satellite entré dans le domaine de son hôte, quelle que soit sa masse.

**Remplacement proposé :**

> Pris isolément, son seuil de polarisation ($V_\infty \simeq 28$--$51\,\mathrm{km\,s^{-1}}$) dépasse de loin celui de $K_u$. S'il restait polarisable dans le domaine de la Voie lactée, sa charge ne sentirait pas sa propre gravité, ses $3{,}3\times10^9\,M_\odot$ de baryons n'en retiendraient contre la marée que $1$--$1{,}5\times10^{10}\,M_\odot$ aujourd'hui (rayon de marée $6$--$8\,\mathrm{kpc}$), $2$--$4\times10^{10}$ en moyenne sur sa chute, et le réflexe tomberait à $2$--$8\,\mathrm{km\,s^{-1}}$ \st{C}. Ce n'est pas $K_u$ (il faudrait le multiplier par trois à dix, ce que SPARC exclut) mais une seule polarisation par milieu qui le rend non polarisable.

**Texte actuel** (l. 460) : « la charge de l'hôte, collisionnelle, la décape et freine son cœur~: le réflexe du Grand Nuage tombe à $2$--$8\,\mathrm{km\,s^{-1}}$ \st{Ca}. »

**Remplacement proposé :** « la charge de l'hôte, collisionnelle, la décaperait et freinerait son cœur~: le réflexe du Grand Nuage tomberait à $2$--$8\,\mathrm{km\,s^{-1}}$ \st{Ca}. »

Voir aussi M8 pour la fin de la l. 460.

### G3. l. 213 : « 100–170 kpc [...] au lieu de $r_{\mathrm{ex}}$ » contredit le nouvel inventaire

**Le problème.** Avec l'inventaire de Kravtsov, $r_{\mathrm{ex}} = 107$ et $137$ kpc pour $M_b = 3\times10^9$ et $3\times10^{10}$ (l. 396). La couche de $K_u$ ne peut donc pas ramener le rayon de la loi à 100–170 kpc « au lieu de $r_{\mathrm{ex}}$ » : 100–170 kpc est égal ou supérieur à $r_{\mathrm{ex}}$. La phrase date de l'inventaire double ($r_{\mathrm{ex}} \sim 210$–$270$ kpc).

**Texte actuel :**

> ramène le rayon où la loi tient au repos à $100$--$170\,\mathrm{kpc}$ pour $M_b = 3\times10^9$--$3\times10^{10}\,M_\odot$, au lieu de $r_{\mathrm{ex}}$~; la vitesse de lentille à $300\,\mathrm{kpc}$ peut y tomber de $15$ à $40\,\%$ sous la loi \st{C}.

**Remplacement proposé** (à confirmer par l'auteur : les 15–40 % ont-ils été calculés avec l'inventaire double ?) :

> ramène le rayon où la loi tient au repos à $100$--$170\,\mathrm{kpc}$ pour $M_b = 3\times10^9$--$3\times10^{10}\,M_\odot$, soit environ la moitié de $r_{\mathrm{ex}}$ pour un inventaire double et à peu près $r_{\mathrm{ex}}$ pour celui de Kravtsov ($107$--$137\,\mathrm{kpc}$)~; avec l'inventaire double, la vitesse de lentille à $300\,\mathrm{kpc}$ peut y tomber de $15$ à $40\,\%$ sous la loi \st{C}.

---

## 2. Problèmes Moyens

### M1. l. 235 : couverture des 175 galaxies obtenue avec l'inventaire double, sans le dire

**Le problème.** La l. 235 utilise des halos « assignés par la masse baryonique ». Selon la l. 396, c'est l'inventaire double (« deux fois plus si l'on applique la relation à la masse baryonique »). Les nombres 175/175 et 169/175 ne valent donc pas pour l'inventaire de Kravtsov retenu ailleurs.

**Texte actuel :** « Avec des halos hérités assignés par la masse baryonique~\cite{kravtsov2018, dutton2014}, la charge du domaine couvre la masse fantôme au dernier point mesuré pour les 175 galaxies, et ce point est aussi en deçà de la couche de $K_u$ pour 169 d'entre elles. »

**Remplacement proposé :** « Avec des halos hérités assignés par la relation de Kravtsov appliquée à la masse baryonique~\cite{kravtsov2018, dutton2014}, soit l'inventaire double qui fait jeu égal en lentille, la charge du domaine couvre la masse fantôme au dernier point mesuré pour les 175 galaxies, et ce point est aussi en deçà de la couche de $K_u$ pour 169 d'entre elles. »

Il faut ajouter le chiffre obtenu avec l'inventaire de Kravtsov s'il est disponible.

### M2. l. 244 contre l. 452 : deux « χ² = 73 » qui ne désignent pas la même chose

**Le problème.** Dans le texte principal, 73 est la théorie (inventaire double) contre 74 pour la loi, sur 28 points de Brouwer. En annexe, 73 est la loi, sur 32 points de Mistele. Le lecteur croira à une erreur.

**Texte actuel** (l. 452) : « la loi donne $\chi^2 = 73$ sur 32 points~; la théorie, qui suit la loi jusqu'à l'épuisement de la charge, fait jeu égal avec la loi pour un inventaire double de celui de Kravtsov »

**Remplacement proposé :** « la loi donne $\chi^2 = 73$ sur ces 32 points (vitesses circulaires de Mistele et al., distinctes des 28 points de profil de Brouwer et al. utilisés en section~\ref{sec:obs})~; la théorie, qui suit la loi jusqu'à l'épuisement de la charge, fait jeu égal avec la loi pour un inventaire double de celui de Kravtsov »

L'auteur doit vérifier que les deux 73 sont bien deux calculs distincts.

### M3. l. 404 contre l. 430 : portée des collisions

**Le problème.** La « voie de Bose » dit que les collisions « ne portent l'équilibre que jusqu'à 25–130 kpc ». La l. 430 dit que le calcul cinétique thermalise « jusqu'à 300 kpc dans une grande spirale pour $mc^2 \gtrsim 3\times10^{-3}$ eV » ; or $\sigma/m \propto m^5$ est énorme vers 1 eV. La limite qui reste est dynamique (« jusqu'à ~150 kpc dans la Voie lactée en un temps de Hubble », l. 430).

**Texte actuel :** « mais celles-ci ne portent l'équilibre que jusqu'à $25$--$130\,\mathrm{kpc}$, quand les lentilles exigent la loi jusqu'à $150$--$280\,\mathrm{kpc}$ \st{C, Ca}. »

**Remplacement proposé** (si 25–130 kpc vient d'un ancien canal de collisions) : « mais la redistribution de la charge ne met la loi en place que jusqu'à $\sim150\,\mathrm{kpc}$ dans la Voie lactée en un temps de Hubble (paragraphe~\ref{app:contact}), quand les lentilles exigent la loi jusqu'à $150$--$280\,\mathrm{kpc}$ \st{C, Ca}. »

Sinon, il faut préciser de quelles collisions il s'agit.

### M4. l. 215 et l. 269 : « huit fois trop » ne découle pas des nombres donnés

**Le problème.** Le texte donne $\dot\Omega_p \simeq -15$ à $-22$ (et $-19$ pour toute $m$) contre $-4{,}5 \pm 1{,}4$, soit un rapport de 3,3 à 4,9. Le couple vaut « environ cinq fois celui d'un halo ». Aucun nombre ne donne 8.

**Texte actuel** (fin de la l. 215) : « la charge, condensée là où la densité est la plus forte, freine environ huit fois trop. »
**Remplacement proposé :** « la charge, condensée là où la densité est la plus forte, freine environ quatre fois trop ($\dot\Omega_p \simeq -19$ contre $-4{,}5 \pm 1{,}4$). »

**Texte actuel** (l. 269) : « (i) les barres, freinées environ huit fois trop par la charge froide »
**Remplacement proposé :** « (i) les barres, freinées environ quatre fois trop par la charge froide »

Si le facteur 8 a une autre origine (par exemple le dossier 1141), il faut la citer dans le texte.

### M5. l. 38 (résumé) : affirmation trop large sur les sphéroïdes

**Le problème.** La l. 248 limite l'accord aux sept sphéroïdes à formation stellaire brève : Fornax est 0,6 dex trop dense et Sextans fait exception pour les dispersions.

**Texte actuel :** « sa charge reste une poussière ordinaire, qui reproduit la densité centrale des sphéroïdes de la Voie lactée. »
**Remplacement proposé :** « sa charge reste une poussière ordinaire, qui reproduit sans paramètre ajusté la densité centrale des sphéroïdes de la Voie lactée à formation stellaire brève. »

### M6. l. 82 et l. 90 : « le soutien et la cohésion d'un domaine ne lisent que sa propre charge » contre $\mathbf X \equiv \Pv + \sum_k\lambda_k\mathbf P_{c,k}$

**Le problème.** Telle qu'elle est écrite, l'action fait lire $U_u(|\mathbf X|)$ et $|D\mathbf X|^2$ sur la somme de tous les domaines, ce qui est un soutien commun. Les l. 215 et 460 exigent au contraire un soutien propre à chaque domaine.

**Texte actuel** (fin de la l. 82) : « Le soutien et la cohésion d'un domaine ne lisent que sa propre charge, pondérée par $\lambda_k$ \st{P}. »

**Remplacement proposé :** « Le soutien et la cohésion d'un domaine ne lisent que sa propre charge, pondérée par $\lambda_k$ \st{P}~: les rotors étant partagés et libérés une seule fois par le milieu (section~\ref{sec:phases}), un seul $\lambda_k$ est non nul en chaque point, et $\mathbf X$ ne lit localement que la polarisation de la charge de ce domaine. »

Voir aussi G1, qui supprime le [O] contradictoire de la l. 430.

### M7. l. 235 : comparaison à un halo NFW (ΛCDM) utilisée comme argument

**Le problème.** C'est contraire à la règle de la maison.

**Texte actuel :** « À vitesse plate fixée, la loi restitue $72$ à $93\,\%$ de la diversité observée des courbes internes, contre $37$ à $52\,\%$ pour un halo NFW moyen chez les naines~\cite{oman2015}. »

**Remplacement proposé :** « À vitesse plate fixée, la loi restitue $72$ à $93\,\%$ de la diversité observée des courbes internes des naines~\cite{oman2015}. »

### M8. l. 460 : justification périmée

**Le problème.** La phrase finale attribue la non-polarisation des sphéroïdes à la raideur du champ d'état. Le texte principal (l. 215) l'attribue maintenant à une seule polarisation par milieu, pour tout satellite. Le titre du paragraphe laisse aussi croire qu'il décrit l'état actuel.

**Texte actuel :** « Un sphéroïde en orbite et dominé par sa charge doit donc être non polarisable, sa charge tombant alors avec ses étoiles~: c'est ce que donne la raideur du champ d'état pour les petits sphéroïdes (section~\ref{sec:phases}). »
**Remplacement proposé :** « Un sphéroïde en orbite et dominé par sa charge doit donc être non polarisable, sa charge tombant alors avec ses étoiles~: c'est ce qu'impose, pour tout satellite entré dans le domaine de son hôte, une seule polarisation par milieu (section~\ref{sec:phases}). »

**Titre actuel :** « \paragraph{Charge d'un satellite polarisable \st{D, Ca}.} »
**Titre proposé :** « \paragraph{Si un satellite restait polarisable \st{D, Ca}.} »

### M9. l. 266 (texte principal, question 6) : historique d'une solution proposée et non retenue

**Le problème.** Le passage enfreint la règle 5 (pas d'historique de branches abandonnées dans le texte principal), et il est long.

**Texte actuel :** « Une solution de surface a été proposée~: une énergie d'interface qui dépend du flux de polarisation et restitue la chaleur latente au quantum qui traverse, des excitations de surface en nombre conservé qui résistent à la compression, et un carré orienté du gradient du champ d'état qui fixe une paroi mince ($\simeq 0{,}85\,\mathrm{kpc}$). Ses relations analytiques sont exactes et ses équilibres radiaux et de forme stables, y compris avec l'inventaire de Kravtsov~; mais elle ajoute un champ de surface, plusieurs constantes et l'égalité imposée de deux énergies d'activation, et elle rend presque gratuit le bord d'un domaine isolé, ce qui demanderait de refaire le tri des naines \st{Ca, O}. »

**Remplacement proposé :** « Une énergie d'interface qui restitue la chaleur latente au quantum qui traverse tient une paroi mince ($\simeq 0{,}85\,\mathrm{kpc}$) avec des équilibres stables, mais au prix d'un champ de surface et de plusieurs constantes, et en rendant presque gratuit le bord d'un domaine isolé \st{Ca, O}. »

### M10. l. 215 : paragraphe de 9 700 caractères sous le titre « Une seule polarisation par milieu »

**Le problème.** Le paragraphe traite aussi du frottement, du moment angulaire, des barres, de la couche du disque, de la force verticale, de la charge tiède, de la loi de champ et de la relation de Milgrom. Il est illisible et contient l'examen d'une branche alternative (charge isotherme ou tiède).

**Remplacement proposé :** insérer des titres de paragraphe devant les phrases suivantes, sans toucher au reste.

- « Ce qui décide d'une fusion est alors le frottement dynamique » → précéder de `\paragraph{Frottement dynamique et moment angulaire \st{C}.}` et remplacer « Ce qui décide d'une fusion est alors » par « Ce qui décide d'une fusion est ».
- « À la traversée d'un disque mince » → précéder de `\paragraph{Couche de charge et force verticale \st{D, C}.}`
- « Les barres sont le test le plus défavorable » → précéder de `\paragraph{Barres \st{C}.}`
- « La loi n'est pas une formule point par point » → précéder de `\paragraph{Loi de champ dans les disques \st{D, C}.}`
- « Une charge sans collisions sous soutien complet » → précéder de `\paragraph{Retour sur les barres~: charge chaude ou tiède \st{D, Ca}.}`

L'examen de la charge isotherme en gravité ordinaire (de « Les dispersions observées étant celles des baryons » jusqu'à « les données le rejettent galaxie par galaxie \st{D, C}. ») devrait aller à l'annexe~\ref{app:charge}. Dans le texte principal, le remplacer par : « Une charge isotherme ou tiède freinerait les barres comme un halo usuel, mais aucun mécanisme de l'action ne règle sa dispersion sur les baryons (annexe~\ref{app:charge}) \st{D, C}. »

---

## 3. Problèmes Mineurs

### m1. l. 233, 235 et 239 : la fonction « simple » de MOND comme témoin

**Le problème.** C'est à la limite de la règle « comparé à MOND comme critère ». La l. 175 (écart de 3,5 %) est factuelle et suffit.

- **l. 233, texte actuel :** « ~; la fonction «~simple~» de MOND sert de témoin. »
  **Proposé :** « . » (supprimer la proposition).
- **l. 235, texte actuel :** « une dispersion de $0{,}133$~dex (témoin~: $-0{,}001$ et $0{,}133$) » et « médian de $3{,}37$ (témoin~: $3{,}36$) »
  **Proposé :** « une dispersion de $0{,}133$~dex » et « médian de $3{,}37$ ».
- **l. 239 :** on peut garder la courbe tiretée comme repère visuel, en remplaçant « Droite~: écart relatif de la loi à MOND «~simple~». » par « Droite~: écart relatif entre la loi et la fonction «~simple~» ($\le 3{,}5\,\%$). »

### m2. l. 444 contre l. 242

**Le problème.** La même amélioration du χ² est donnée deux fois avec deux bornes basses différentes.

**Texte actuel** (l. 444) : « améliore le $\chi^2$ total de $1\,510$--$1\,850$ »
**Proposé :** « améliore le $\chi^2$ total de $1\,500$ à $1\,850$ » (ou mettre 1 510 aux deux endroits).

### m3. l. 404 : « SPARC (3168 points) »

**Le problème.** Ailleurs, l'article utilise 2 693 points (l. 235) et 2 651 points (l. 388). Le troisième décompte n'est pas expliqué.

**Proposé :** « sur SPARC (3168 points, sans la coupure de qualité de la section~\ref{sec:obs}) ». La formulation est à confirmer par l'auteur.

### m4. l. 269 : pente des cœurs d'amas plus étroite que l'annexe

**Le problème.** La l. 456 donne une pente de la charge de 1,0–1,4 sans frottement, 0,85–0,89 avec frottement et 0,7–0,85 avec sillage renforcé.

**Texte actuel :** « où la charge figée garde une pente $\simeq 0{,}85$--$1$ contre $0{,}5$ observé »
**Proposé :** « où la charge figée garde une pente $\simeq 0{,}7$--$1$ contre $0{,}5$ observé »

### m5. l. 244 : début de la décroissance

**Le problème.** Avec l'inventaire de Kravtsov, la charge s'épuise dès 100–250 kpc.

**Texte actuel :** « Elle prédit une décroissance de la vitesse vue en lentille au-delà de $0{,}3$ à $0{,}5\,\mathrm{Mpc}$ »
**Proposé :** « Elle prédit une décroissance de la vitesse vue en lentille au-delà de $0{,}1$ à $0{,}5\,\mathrm{Mpc}$ selon l'inventaire »

### m6. l. 396 : historique de versions

**Texte actuel :** « (deux fois plus si l'on applique la relation à la masse baryonique plutôt qu'à la masse stellaire, comme dans les versions antérieures) »
**Proposé :** « (deux fois plus si l'on applique la relation à la masse baryonique plutôt qu'à la masse stellaire~: c'est l'inventaire double de la section~\ref{sec:obs}) »

### m7. l. 353 : historique

**Texte actuel :** « $K_u$ n'est plus un régulateur~: »
**Proposé :** « $K_u$ n'est pas un régulateur~: »

### m8. l. 454 : étiquette hors nomenclature

**Le problème.** « non aveugle » ne figure pas dans la liste des statuts de la l. 41.

**Texte actuel :** « \paragraph{Seuil de phase~: elliptiques et groupes X \st{C, non aveugle}.} »
**Proposé :** « \paragraph{Seuil de phase~: elliptiques et groupes X \st{C}.} »

Ajouter en fin de paragraphe : « Cette comparaison n'a pas été faite en aveugle. »

### m9. l. 215 : collision de notation

**Le problème.** $\Lambda$ désigne déjà le multiplicateur de l'éq. (L2) et sert dans $\Lambda_{\mathrm{eff}}$.

**Texte actuel :** « la chaleur latente $-\sigma_*^2\rho_{\mathcal W}\Lambda$ lit la densité totale et la fraction totale $\Lambda = \sum_k\lambda_k \le 1$ de rotors actifs »
**Proposé :** « la chaleur latente $-\sigma_*^2\rho_{\mathcal W}\lambda_{\mathrm{tot}}$ lit la densité totale et la fraction totale $\lambda_{\mathrm{tot}} = \sum_k\lambda_k \le 1$ de rotors actifs »

### m10. l. 430 : « elle » sans antécédent

**Texte actuel :** « ~; au-delà de $10^{-2}\,\mathrm{eV}$, elle est un fluide collisionnel. Très dégénérée, elle se condense »
**Proposé :** « . Au-delà de $10^{-2}\,\mathrm{eV}$, la charge est un fluide collisionnel. Très dégénérée, elle se condense »

### m11. Étiquettes manquantes ou en retrait sur le résultat principal

- **l. 105, texte actuel :** « \paragraph{Contact de volume et comptage dans l'action.} »
  **Proposé :** « \paragraph{Contact de volume et comptage dans l'action \st{D}.} »
- **l. 254, texte actuel :** « \paragraph{Réflexe de la Voie lactée \st{C}.} »
  **Proposé :** « \paragraph{Réflexe de la Voie lactée \st{C, Ca}.} ». Le résultat de la théorie (21–25 / 4–5 km/s) est [Ca].

### m12. l. 261 contre l. 406 : même affirmation, deux statuts

**Le problème.** La l. 406 tague [Ca] l'affirmation que les baryons ne peuvent pas servir de puits.

**Texte actuel** (l. 261) : « et aucun canal ne peut céder l'énergie de la charge aux baryons \st{D, C}. »
**Proposé :** « et aucun canal ne peut céder l'énergie de la charge aux baryons \st{D, Ca}. »

### m13. l. 323 : paragraphe mal placé

**Le problème.** « Les barres géantes précoces ne font pas obstacle » se trouve dans le paragraphe « Couplage partiel » de l'annexe des rotors.

**Proposé :** en faire un paragraphe propre, `\paragraph{Barres précoces \st{C}.} La loi d'aire plafonne la charge sous le rayon effectif...`, placé en annexe~\ref{app:charge} ou \ref{app:obs}.

### m14. l. 38 (résumé) : lien logique obscur

**Texte actuel :** « Le réflexe de la Voie lactée sous l'effet du Grand Nuage de Magellan reste inexpliqué, et la charge doit être assez froide pour porter la loi~: dans le volume polarisable, la cohésion longitudinale équivaut à un contact répulsif. Si ce contact reste local »

**Proposé :** « Le réflexe de la Voie lactée sous l'effet du Grand Nuage de Magellan reste inexpliqué. La charge doit être assez froide pour porter la loi. Dans le volume polarisable, la cohésion longitudinale équivaut à un contact répulsif entre quanta~; si ce contact reste local »

### m15. l. 197 contre l. 396 : arrondi

**Le problème.** La l. 396 donne $r_{\mathrm{ex}}$ = 254 kpc à $10^{11}\,M_\odot$, et la l. 197 dit « 100–250 kpc ». L'écart est tolérable ; pour être exact, remplacer à la l. 197 « $100$--$250\,\mathrm{kpc}$ selon la masse » par « $110$--$250\,\mathrm{kpc}$ selon la masse ($M_b = 3\times10^9$ à $10^{11}\,M_\odot$) ».

La l. 244 (« dès $100$--$250\,\mathrm{kpc}$ ») peut rester telle quelle.

---

## 4. Points signalés sans correction demandée

- **l. 49** : « ΛCDM explique la première régularité, MOND la seconde » est une phrase de filiation, permise.
- **l. 440** : « ni la cuspide NFW, ni un cœur plat » est descriptif.
- **l. 267 (question 7)** : « sa charge doit s'effondrer en un temps dynamique » s'accorde avec la l. 215, qui dit que le satellite survit comme poussière. On peut reformuler en « sa charge redevient une poussière » pour éviter « s'effondrer ».
