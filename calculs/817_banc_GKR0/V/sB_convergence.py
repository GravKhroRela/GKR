"""817-V B : convergence de la grille (4000 -> 16000 points) pour la convention principale."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from base817 import *
from sB_tenue import run
F5 = dict(np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fits_Ud0.5.npz')))
for n in (4000, 16000):
    P = run(F5, npt=n)
    cov = np.array([r['couvert'] for r in P]); Q = np.array([r['Q'] for r in P]); req = np.array([r['R_eq'] for r in P]) / KPC
    print(f"npt = {n:5d} : f_cov = {cov.sum()}/175 ; Q=1 : {cov[Q==1].sum()}/99 ; R_eq median (couvertes) = {np.median(req[cov]):.3f} kpc")
