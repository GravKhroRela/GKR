"""Dossier 1118 (V), A1: lighter runner for the galaxies not yet fitted by v1118_fitP.py (CPU shared with other jobs).
Configs: Upsilon fixed, eta=0 (errV and 5% floor) and eta=0.5 (errV). V2 and (eta=0.5, floor) only for the
galaxies done by the full runner. Placeholders (empty files) mark galaxies to do; writes fitsP/DONE at the end."""
import sys, os, time, pickle, glob
sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
import v1118_core as c
import v1118_fitP as F
OUT = F.OUT
def fit_galaxy(g):
    fn = OUT + g['name'] + '.pkl'
    if os.path.exists(fn) and os.path.getsize(fn) > 0: return g['name'], 'skip'
    t = time.time()
    S = c.PSolver(g, hmax=0.03)
    out = dict(gal=g)
    for eta, floor in ((0.0, 0.0), (0.0, 0.05), (0.5, 0.0)):
        out[(False, floor, eta)] = F.fit_cfg(g, S, False, floor, eta)
    if os.path.exists(fn) and os.path.getsize(fn) > 0: return g['name'], 'done-by-full'
    pickle.dump(out, open(fn, 'wb'))
    return g['name'], time.time() - t
if __name__ == '__main__':
    gal = c.load_sample()
    for g in gal:
        fn = OUT + g['name'] + '.pkl'
        if not os.path.exists(fn): open(fn, 'wb').close()   # placeholder: makes the full runner skip it
    todo = [g for g in gal if os.path.getsize(OUT + g['name'] + '.pkl') == 0]
    from multiprocessing import Pool
    with Pool(2) as p:
        for a in p.imap_unordered(fit_galaxy, todo): print(*a, flush=True)
    # wait until no placeholder remains (galaxies still running in the full runner)
    while any(os.path.getsize(f) == 0 for f in glob.glob(OUT + '*.pkl')): time.sleep(20)
    open(OUT + 'DONE', 'w').close()
