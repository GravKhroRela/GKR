"""Exécute un script de calcul depuis la racine du dépôt, en ajoutant son répertoire au chemin de recherche
et en résolvant les fichiers voisins qu'il ouvre par un nom simple."""
import builtins, os, runpy, sys
racine = os.path.dirname(os.path.abspath(__file__)); os.chdir(racine)
script = os.path.abspath(sys.argv[1]); dossier = os.path.dirname(script)
sys.path.insert(0, dossier); sys.argv = sys.argv[1:]
_open = builtins.open
def _open_local(f, *a, **k):
    if isinstance(f, str) and not os.path.isabs(f) and not os.path.exists(f) and os.path.exists(os.path.join(dossier, f)):
        f = os.path.join(dossier, f)
    return _open(f, *a, **k)
builtins.open = _open_local
runpy.run_path(script, run_name='__main__')
