import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from model import load
data = load(os.path.join(HERE, '..', 'data', 'freundlich22_table1.csv'))
S = np.load(os.path.join(HERE, 'c234_ref.npy'))
obs = np.array([d['sigma'] for d in data]); err = np.array([d['sigma_err'] for d in data])
MODELS = ['pol', 'pol_trunc', 'a', 'b', 'newt', 'efe_avg', 'efe_par']
for mi, m in enumerate(['pol', 'b', 'efe_avg']):
    j = MODELS.index(m)
    for bi, b in enumerate([0.0, 0.5]):
        p = S[:, 2 * j + bi]
        t = ((p - obs) / err)**2
        w = 1 / err**2
        print(f"{m:8s} beta={b}: chi2(obs err)={t.sum():6.2f}, without J130005: {t.sum()-t[7]:6.2f}, "
              f"weighted mean obs/pred={np.sum(w*obs/p)/np.sum(w):.3f}, best uniform scale s (sigma_pred*s) chi2-min: "
              f"{np.sum(w*obs*p)/np.sum(w*p*p):.3f}")
