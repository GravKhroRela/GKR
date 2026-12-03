# GKR — codes de calcul de l'article « Gravitation khronodynamique relativiste »

Ce dépôt contient les scripts des résultats calculés de l'article (statuts **C** et **Ca**), les protocoles écrits avant chaque calcul et des copies des données publiques utilisées.

Auteur de la théorie : D. Korenblum.

## Organisation

| Dossier | Contenu |
|---|---|
| `calculs/NNN_nom/` | Un dossier de travail par étude, numéroté comme dans le journal de recherche. Il contient le protocole (`PROTOCOLE_NNN.md` ou `protocole_NNN.md`), le calcul principal `E/` et la vérification indépendante `V/` (second code écrit sans lire le premier), ainsi que les sorties de référence (`*.txt`, `*.json`, `*.out`). |
| `donnees/` | Copies des données publiques, avec leur source (voir `donnees/SOURCES.md`). |
| `CORRESPONDANCE.md` | Table qui relie chaque résultat calculé de l'article au script qui le produit, avec son état de vérification. |

Les statuts de l'article sont :
- **C** : calculé, puis recalculé indépendamment par un second code ;
- **Ca** : calculé une seule fois.

## Environnement

Python ≥ 3.10, avec `numpy` et `scipy` (`matplotlib` pour quelques figures). Aucun autre paquet n'est requis.

```bash
pip install -r requirements.txt
```

## Exécution

Tous les chemins sont relatifs à la **racine du dépôt**. On lance donc chaque script depuis la racine :

```bash
python calculs/879_sparc_halo_baryonique/e_879.py
```

Le script `lancer.py` exécute un script depuis la racine et place son répertoire dans le chemin de recherche ; certains scripts lisent des fichiers voisins :

```bash
python lancer.py calculs/879_sparc_halo_baryonique/e_879b.py
```

Les sorties de référence obtenues lors des calculs originaux sont conservées à côté des scripts. Certains scripts réutilisent le code d'un dossier antérieur (`exec(open('calculs/…').read())`) : ce dossier est inclus.

## Limites connues

- Les scripts des études antérieures au dossier 787 n'ont pas été conservés ; les résultats correspondants sont signalés dans `CORRESPONDANCE.md` et seront recalculés.
- Plusieurs calculs des dossiers 897 à 920 ont été faits dans un environnement interactif dont le code n'a pas été archivé ; ils sont signalés de la même façon.
- Les scripts reflètent l'état du calcul au moment où il a été fait ; les noms de variables et les commentaires sont en français.

## Licence

Le code et la documentation sont distribués sous licence MIT (fichier `LICENSE`). Les fichiers de `donnees/` sont des copies de publications tierces et restent soumis aux conditions de leurs sources : citer les articles d'origine (`donnees/SOURCES.md`).

## Citation

Voir `CITATION.cff`.
