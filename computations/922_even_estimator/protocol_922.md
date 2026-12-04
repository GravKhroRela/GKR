# Protocole 922 — Refonte du cœur du secteur tardif sans particule (3 déc. 2026)

Demande de l'auteur : examiner une refonte du verrouillage et de la lecture de la variance,
hors des familles fermées en 921. Aucune modification de l'article (changement d'action = décision de l'auteur).

## Pistes
R1. Estimateur pair sous conjugaison de charge (C : Psi -> Psi*), bâti sur le tenseur cinétique
    S^{mu nu} = Re(d^mu Psi* d^nu Psi) lu dans le repère de l'horloge et lissé par W
    (le bilinéaire mixte Re(d_T Psi* D Psi), densité d'impulsion, absent de 921(a)).
R2. Verrouillage : classer toutes les formes locales quadratiques du premier ordre selon
    (i) verrouillage du rythme de phase, (ii) principe d'équivalence pour les deux branches.
R3. Si R1 passe et R2 ne le permet pas : nouvelle exigence sur f- fixée par le principe
    d'équivalence (et non plus par l'estimateur), à confronter aux bornes publiées.

## Critères (fixés avant calcul)
E-C1 Positivité exacte : sigma^2 >= 0 pour tout Psi (pas seulement à O(sigma^4/c^2)).
E-C2 Nul pour un flot unique stationnaire, quel que soit l'écart Q_T - rythme de phase.
E-C3 Insensible à la branche : sigma inchangé sous Psi -> Psi* et pour tout mélange f-.
E-C4 Interférences particule/antiparticule : résidu lissé < 1e-6 sigma^2 dans un halo
     (ou nul) ; mode homogène : contribution nulle.
E-C5 Limite une branche : égal à l'estimateur actuel à O(sigma^2/c^2) relatif => SPARC inchangé.
E-C6 Premier ordre en temps, local avant lissage, aucun champ nouveau.
L-C1 Verrouillage : force du premier ordre nulle au verrouillage pour la branche verrouillée.
L-C2 Principe d'équivalence : énergie au repos = inertie pour chaque branche présente.
SOLUTION si E-C1..6 passent et si f- requis (via L-C2) est atteint par une voie déjà connue ;
PARTIEL si E passe mais f- requis reste hors d'atteinte ; ÉCHEC si E échoue.

## Vérification
E : analytique (ce dossier). V : réseau numérique indépendant (champ 3D lissé, mélanges de flots),
écrit sans lire les formules de E au-delà de la définition de l'estimateur.
