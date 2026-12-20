# v1271_q3_fit.py -- chi2 KiDS du profil d'equilibre (f=1, R=r_ta) en fonction de e
# usage : definir v_mc2tag (ex. '3eV') avant exec
import sys, glob, importlib
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
v_dir = '/home/claude/dossiers/1271_equilibre_global_lentilles/V/'
sys.path.insert(0, v_dir)
import v1271_core as C; importlib.reload(C)
import v1271_lens as LN; importlib.reload(LN)
K = LN.v_load_kids(); nR = K['nR']
out = open(v_dir + 'v1271_q3_fit_%s_out.txt' % v_mc2tag, 'w')
def pr(s):
    print(s); out.write(s + '\n'); out.flush()
files = sorted(glob.glob(v_dir + 'v1271_kids_grid_%s_G*.npz' % v_mc2tag))
L = []; D = []; I = []
for f in files:
    z = np.load(f)
    ok = ~np.all(np.isnan(z['DS'][:, :, 0]), axis=1)
    L.append(z['logMb'][ok]); D.append(z['DS'][ok]); I.append(z['INFO'][ok]); eg = z['e']
lm = np.concatenate(L); DS = np.concatenate(D); INFO = np.concatenate(I)
o = np.argsort(lm); lm = lm[o]; DS = DS[o]; INFO = INFO[o]
pr('grille : log Mb = %s ; e = %s' % (' '.join('%.2f' % x for x in lm), ' '.join('%g' % x for x in eg)))
law = np.load(v_dir + 'v1271_q3_law.npz')
chi_law = float(law['chi2']); chi_1269 = 141.6
x1269 = np.array([10.32, 10.79, 10.93, 11.12])
pr('reference loi sans bord : chi2(V) = %.2f (Mb libres, log Mb = %s) ; dossier 1269 : %.1f' % (chi_law, ' '.join('%.3f' % v for v in law['x']), chi_1269))
lo, hi = lm.min(), lm.max()
res = []
for j, e in enumerate(eg):
    good = ~np.isnan(DS[:, j, 0])
    if good.sum() < 4:
        pr('e=%g : grille incomplete' % e); continue
    sp = CubicSpline(lm[good], DS[good, j, :], axis=0)
    def model(x):
        return np.concatenate([sp(np.clip(v, lm[good].min(), lm[good].max())) for v in x])
    chi = lambda x: LN.v_chi2(model(x), K) + 1e6 * np.sum(np.maximum(0, np.abs(np.asarray(x) - 0.5 * (lm[good].min() + lm[good].max())) - 0.5 * (lm[good].max() - lm[good].min())) ** 2)
    c_fix = chi(x1269)
    c_fixV = chi(law['x'])
    best = None
    for x0 in (x1269, law['x']):
        r = minimize(chi, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-5, maxiter=3000))
        if best is None or r.fun < best.fun:
            best = r
    edge = np.any(np.abs(best.x - lm[good].min()) < 0.02) or np.any(np.abs(best.x - lm[good].max()) < 0.02)
    # chi2 par tranche (diagonale de blocs, indicatif)
    mres = K['data'] - model(best.x)
    pr('e=%-6g chi2(Mb fixes 1269)=%.2f  chi2(Mb fixes V)=%.2f  chi2(Mb libres)=%.2f  dchi2 vs loi V=%+.2f vs 141.6=%+.2f  log Mb=%s%s' %
       (e, c_fix, c_fixV, best.fun, best.fun - chi_law, best.fun - chi_1269, ' '.join('%.3f' % v for v in best.x), '  [BORD DE GRILLE]' if edge else ''))
    res.append((e, c_fix, c_fixV, best.fun, *best.x))
res = np.array(res)
np.savetxt(v_dir + 'v1271_q3_fit_%s.txt' % v_mc2tag, res, header='e chi2_fix1269 chi2_fixV chi2_free logMb1 logMb2 logMb3 logMb4')
# seuil e ou dchi2 = +4 (interpolation lineaire en e)
for col, name in ((3, 'Mb libres'), (1, 'Mb fixes 1269')):
    for ref, rn in ((chi_law, 'loi V'), (chi_1269, '141.6')):
        d = res[:, col] - ref
        ok = d <= 4
        s = 'tous' if ok.all() else ('aucun' if not ok.any() else 'e <= %.4f' % np.interp(4, d[res[:, 0] > 0], res[res[:, 0] > 0, 0]) )
        pr('  %s, ref %s : dchi2<=4 pour %s' % (name, rn, s))
# profils de vitesse lensing indicatifs : rf et Mc/M au centre de chaque tranche
for k, x in enumerate(law['x']):
    i = np.argmin(np.abs(lm - x))
    pr('  tranche %d (log Mb~%.1f) : Vf=%.0f km/s, r_ta=%.0f kpc ; rf(e) = %s' % (k + 1, lm[i], INFO[i, 0, 3], INFO[i, 0, 1], ' '.join('%g:%.0f' % (e, r) for e, r in zip(eg[1:], INFO[i, 1:, 1]))))
out.close()
