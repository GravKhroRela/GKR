"""Run a computation script from the repository root, adding its folder to the search path
and resolving the neighbouring files that it opens by a bare name."""
import builtins, os, runpy, sys
root = os.path.dirname(os.path.abspath(__file__)); os.chdir(root)
script = os.path.abspath(sys.argv[1]); folder = os.path.dirname(script)
sys.path.insert(0, folder); sys.argv = sys.argv[1:]
_open = builtins.open
folders = [folder]  # folders searched for a bare name: the script's own, then those of the scripts it reads
def _open_local(f, *a, **k):
    if isinstance(f, str) and not os.path.isabs(f) and not os.path.exists(f):
        for d in folders:
            if os.path.exists(os.path.join(d, f)):
                f = os.path.join(d, f); break
    if isinstance(f, str) and f.endswith('.py') and os.path.exists(f):
        d = os.path.dirname(os.path.abspath(f))
        if d not in folders: folders.append(d)
    return _open(f, *a, **k)
builtins.open = _open_local
runpy.run_path(script, run_name='__main__')
