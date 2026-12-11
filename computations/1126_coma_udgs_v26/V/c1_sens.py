"""C1 sensitivity: state vs M/L +-1 sigma, penalty level (birth/coex/return), Omega_m (charge fraction of Coma)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import model
from model import *

data = load(os.path.join(HERE, '..', 'data', 'freundlich22_table1.csv'))
out = open(os.path.join(HERE, 'c1_sens_out.txt'), 'w')
def P(*a):
    print(*a); print(*a, file=out)

nfw = NFW(1.3e15)
P("State at reference (1.3e15, d_mean) for M/L-1s, M/L, M/L+1s ; pen 12.6")
for dist in ['dmean', 'dproj']:
    P(f" distance: {dist}")
    for d in data:
        R = d['dmean_kpc'] if dist == 'dmean' else d['d_kpc']
        s = []
        for ML in [d['ML'] - d['ML_err'], d['ML'], d['ML'] + d['ML_err']]:
            m = Member(ML * d['L_1e8'] * 1e8, d['Re_kpc'], d['n'])
            s.append('POL' if state(m, nfw, R, want_value=False)['pol'] else 'NP')
        P(f"  {d['name'][:22]:22s} " + ' '.join(f"{x:>4s}" for x in s))

P("\nPolarised count vs penalty (birth 25.1 / coex 12.6 / return 6.3), 1.3e15")
for pen in [25.1, 12.6, 6.3]:
    model.PEN = pen
    for dist in ['dmean', 'dproj']:
        c = 0; names = []
        for d in data:
            R = d['dmean_kpc'] if dist == 'dmean' else d['d_kpc']
            m = Member(d['ML'] * d['L_1e8'] * 1e8, d['Re_kpc'], d['n'])
            p = state(m, nfw, R, want_value=False)['pol']
            c += p
            if not p: names.append(d['name'][:11])
        P(f"  pen={pen:5.1f} {dist}: {c}/11 polarised; NP: {names}")
model.PEN = 12.6

P("\nPolarised count vs charge fraction f_c (Omega_m = 0.30 / 0.31 / 0.32) and without cluster charge in the gain")
for fc in [0.25 / 0.30, 0.26 / 0.31, 0.27 / 0.32, 0.0]:
    model.FC = fc
    for dist in ['dmean', 'dproj']:
        c = 0; names = []
        for d in data:
            R = d['dmean_kpc'] if dist == 'dmean' else d['d_kpc']
            m = Member(d['ML'] * d['L_1e8'] * 1e8, d['Re_kpc'], d['n'])
            p = state(m, nfw, R, want_value=False)['pol']
            c += p
            if not p: names.append(d['name'][:11])
        P(f"  f_c={fc:.3f} {dist}: {c}/11 polarised; NP: {names}")
model.FC = 0.26 / 0.31
out.close()
