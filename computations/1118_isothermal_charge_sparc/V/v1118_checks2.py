"""Dossier 1118 (V): (d) out-of-sample transition test: I1 rho0 fitted on points OUTSIDE [rM,3rM]
(fixed Upsilon, errV), then residuals in the transition compared with L (parameter-free).
(e) observed BTFR scatter for reference: log(Vflat/sqrt2) - log sigma_TF, and correlation of sigma_I2 with Vflat."""
import sys, glob, pickle
sys.path.insert(0, '/home/claude/gkr/dossier_1118/V')
import numpy as np
import v1118_core as c
D = '/home/claude/gkr/dossier_1118/V/'
runs = [pickle.load(open(f, 'rb')) for f in sorted(glob.glob(D + 'fits/*.pkl'))]
out = open(D + 'out_checks2.txt', 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
cf = (False, 0.0)
LNRHO = np.log(np.logspace(2, 12, 41))
xs, ys, yl, names = [], [], [], []
for r in runs:
    g = r['gal']; Mb = r[cf]['I1']['Mb']; rM = np.sqrt(c.G * Mb / c.A0); x = g['r'] / rM
    tr = (x >= 1) & (x <= 3)
    if tr.sum() == 0 or (~tr).sum() < 2: continue
    S = c.IsoSolver(g, hmax=0.03)
    Vb2 = g['Vg'] * abs(g['Vg']) + 0.5 * g['Vd'] * abs(g['Vd']) + 0.7 * g['Vb'] * abs(g['Vb'])
    sig2 = np.sqrt(c.G * Mb * c.A0 / 4)
    def Vm(P):
        Mc = S.Mc(np.exp(P[:, 0]), np.full(len(P), sig2), 0.5, 0.7)
        return np.sqrt(np.clip(Vb2[:, None] + c.G * Mc / g['r'][:, None], 0, None))
    f = lambda P: np.sum((((Vm(P) - g['V'][:, None]) / g['e'][:, None]) ** 2)[~tr], axis=0)
    p, ch, _ = c.zoom_min(f, [LNRHO], nstart=3, K=7)
    v = Vm(np.atleast_2d(p))[:, 0]
    xs.append(np.mean(np.log(v[tr] / g['V'][tr])))
    yl.append(np.mean(np.log(r[cf]['L']['Vmod'][tr] / g['V'][tr])))
    names.append(g['name'])
xs, yl = np.array(xs), np.array(yl)
P('(d) out-of-sample transition, N=%d galaxies: median <ln(V/Vobs)> I1(pred) = %+.3f, L = %+.3f ; median |.| I1 %.3f, L %.3f ; I1 closer than L in %d/%d'
  % (len(xs), np.median(xs), np.median(yl), np.median(abs(xs)), np.median(abs(yl)), np.sum(abs(xs) < abs(yl)), len(xs)))
# (e)
lv, lt, ls2, lvf = [], [], [], []
for r in runs:
    g = r['gal']
    if not g['Vflat'] > 0: continue
    Mb = r[cf]['L']['Mb']
    lt.append(0.25 * np.log10(c.G * Mb * c.A0 / 4)); lv.append(np.log10(g['Vflat'] / np.sqrt(2)))
    ls2.append(np.log10(r[cf]['I2']['sig']))
lv, lt, ls2 = map(np.array, (lv, lt, ls2))
d = lv - lt
P('(e) observed: log(Vflat/sqrt2) - log sigma_TF over %d galaxies with Vflat: median %+.3f, sd %.3f, 1.48 MAD %.3f'
  % (len(d), np.median(d), d.std(), 1.4826 * np.median(abs(d - np.median(d)))))
e = ls2 - lv
P('    I2 sigma vs Vflat/sqrt2: median log ratio %+.3f, 1.48 MAD %.3f, Spearman %.2f'
  % (np.median(e), 1.4826 * np.median(abs(e - np.median(e))), __import__('scipy.stats').stats.spearmanr(ls2, lv)[0]))
b = np.polyfit(lt * 4, lv, 1)[0]
P('    observed slope d log(Vflat)/d log Mb = %.3f (OLS)' % b)
out.close()
