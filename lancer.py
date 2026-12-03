"""Exécute un script de calcul depuis la racine du dépôt, en ajoutant son répertoire au chemin de recherche
et en résolvant les fichiers voisins qu'il ouvre par un nom simple."""
import builtins, os, runpy, sys
racine = os.path.dirname(os.path.abspath(__file__)); os.chdir(racine)
script = os.path.abspath(sys.argv[1]); dossier = os.path.dirname(script)
sys.path.insert(0, dossier); sys.argv = sys.argv[1:]
_open = builtins.open
dossiers = [dossier]  # répertoires où chercher un nom simple : celui du script, puis ceux des scripts qu'il lit
def _open_local(f, *a, **k):
    if isinstance(f, str) and not os.path.isabs(f) and not os.path.exists(f):
        for d in dossiers:
            if os.path.exists(os.path.join(d, f)):
                f = os.path.join(d, f); break
    if isinstance(f, str) and f.endswith('.py') and os.path.exists(f):
        d = os.path.dirname(os.path.abspath(f))
        if d not in dossiers: dossiers.append(d)
    return _open(f, *a, **k)
builtins.open = _open_local
runpy.run_path(script, run_name='__main__')
