"""C2-C4: aperture LOS dispersions for the polarised law, non-polarisable variants (a), (b),
Newtonian baryons, and the external-field (EFE) control; chi^2 and 1/2 sigma counts."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from model import *

data = load(os.path.join(HERE, '..', 'data', 'freundlich22_table1.csv'))
MODELS = ['pol', 'pol_trunc', 'a', 'b', 'newt', 'efe_avg', 'efe_par']

def predict(d, ML, model, beta, nfw, R):
    m = Member(ML * d['L_1e8'] * 1e8, d['Re_kpc'], d['n'])
    rJ = jacobi(m, nfw, R)
    Rap = d['Re_kpc'] * (0.5 if d['central'] else 1.0)
    if model.startswith('efe'):
        return sigma_ap(m, 'efe', beta, Rap, gext=nfw.g(R), efe=model.split('_')[1])
    return sigma_ap(m, model, beta, Rap, rJ=rJ)

def run(M200, dist):
    nfw = NFW(M200)
    res = {}
    for i, d in enumerate(data):
        R = d['dmean_kpc'] if dist == 'dmean' else d['d_kpc']
        m = Member(d['ML'] * d['L_1e8'] * 1e8, d['Re_kpc'], d['n'])
        st = state(m, nfw, R, want_value=False)
        for beta in [0.0, 0.5]:
            for mod in MODELS:
                s0 = predict(d, d['ML'], mod, beta, nfw, R)
                if d['ML_err'] > 0:
                    sp = predict(d, d['ML'] + d['ML_err'], mod, beta, nfw, R)
                    sm = predict(d, max(d['ML'] - d['ML_err'], 1e-3), mod, beta, nfw, R)
                    es = 0.5 * abs(sp - sm)
                else:
                    es = 0.0
                res[(i, beta, mod)] = (s0, es)
        res[(i, 'state')] = st['pol']
        res[(i, 'rJ')] = st['rJ']
        res[(i, 'gext')] = st['gext']
    return res

def chi2(res, beta, chooser, with_ML=True):
    c = 0.0; n1 = n2 = 0; terms = []
    for i, d in enumerate(data):
        mod = chooser(i)
        s, es = res[(i, beta, mod)]
        var = d['sigma_err']**2 + (es**2 if with_ML else 0)
        t = (s - d['sigma'])**2 / var
        c += t; terms.append(t)
        z = abs(s - d['sigma']) / np.sqrt(var)
        n1 += z <= 1; n2 += z <= 2
    return c, n1, n2, terms

if __name__ == '__main__':
    out = open(os.path.join(HERE, 'c234_out.txt'), 'w')
    def P(*a):
        print(*a); print(*a, file=out)
    configs = [(1.3e15, 'dmean'), (1.0e15, 'dmean'), (2.0e15, 'dmean'),
               (1.0e15, 'dproj'), (1.3e15, 'dproj'), (2.0e15, 'dproj')]
    allres = {}
    for M200, dist in configs:
        allres[(M200, dist)] = run(M200, dist)
    ref = allres[(1.3e15, 'dmean')]
    P("Reference: M200 = 1.3e15, c = 4, d_mean. sigma_pred +- ML-propagated error (km/s)")
    for beta in [0.0, 0.5]:
        P(f"\n beta = {beta}")
        P(f"{'name':22s} {'ap':>4s} {'obs':>8s} {'state':>5s} " + ' '.join(f"{m:>12s}" for m in MODELS))
        for i, d in enumerate(data):
            row = f"{d['name'][:22]:22s} {'0.5' if d['central'] else '1.0':>4s} {d['sigma']:4.0f}+-{d['sigma_err']:<3.0f} {'POL' if ref[(i,'state')] else 'NP':>5s} "
            row += ' '.join(f"{ref[(i,beta,m)][0]:6.1f}+-{ref[(i,beta,m)][1]:4.1f}" for m in MODELS)
            P(row)
    P("\ng_ext (total Coma field at R) / a0 per galaxy (1.3e15, d_mean): " +
      ', '.join(f"{ref[(i,'gext')]/A0:.2f}" for i in range(len(data))))

    P("\nchi^2 over 11 UDGs [chi2 obs+ML errors | chi2 obs errors only | n(1sigma) n(2sigma) (obs+ML)]")
    P("thresholds: OUI <= 20.4, PARTIEL <= 40, NON > 40")
    for (M200, dist), res in allres.items():
        npol = sum(res[(i, 'state')] for i in range(len(data)))
        P(f"\n M200={M200:.1e} {dist}: polarised {npol}/11")
        for beta in [0.0, 0.5]:
            choosers = {
                'predicted state, NP->(a)': lambda i: 'pol' if res[(i, 'state')] else 'a',
                'predicted state, NP->(b)': lambda i: 'pol' if res[(i, 'state')] else 'b',
                'all polarised law': lambda i: 'pol',
                'all law truncated at rJ': lambda i: 'pol_trunc',
                'all (a) frozen trunc.': lambda i: 'a',
                'all (b) collapsed': lambda i: 'b',
                'all Newtonian baryons': lambda i: 'newt',
                'all law + EFE (angle avg)': lambda i: 'efe_avg',
                'all law + EFE (parallel)': lambda i: 'efe_par',
            }
            for lab, ch in choosers.items():
                c, n1, n2, _ = chi2(res, beta, ch)
                c0, _, _, _ = chi2(res, beta, ch, with_ML=False)
                P(f"   beta={beta}  {lab:28s} chi2={c:7.2f} | {c0:7.2f} | 1s:{n1:2d} 2s:{n2:2d}")
    # per-galaxy residuals for the reference predicted state
    P("\nPer-galaxy pulls (pred-obs)/err, reference, beta=0: law | (a) | (b) | EFE avg")
    for i, d in enumerate(data):
        pulls = []
        for m in ['pol', 'a', 'b', 'efe_avg']:
            s, es = ref[(i, 0.0, m)]
            pulls.append((s - d['sigma']) / np.sqrt(d['sigma_err']**2 + es**2))
        P(f"{d['name'][:22]:22s} " + ' '.join(f"{p:+6.2f}" for p in pulls))
    # leave-one-out sensitivity of law chi2 (beta=0)
    _, _, _, terms = chi2(ref, 0.0, lambda i: 'pol')
    P("\nLaw (beta=0) chi2 terms: " + ', '.join(f"{t:.2f}" for t in terms))
    np.save(os.path.join(HERE, 'c234_ref.npy'), np.array([[ref[(i, b, m)][0] for m in MODELS for b in [0.0, 0.5]] for i in range(len(data))]))
    out.close()
