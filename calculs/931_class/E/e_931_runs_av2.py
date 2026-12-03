"""931 E, avenant 2 — correspondance correcte avec le bloc khronométrique de l'article : c_chi^2 = 1, beta/alpha = 0, B = 3,
terme de masse c_chi^2 k_Y0^2 = 3 Y Omega_dm H0^2 / (alpha (1 - Y)) avec alpha = 1e-7. Réutilise e_931_runs.py (fonctions run, compare)."""
import sys, os, runpy
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, 'e_931_runs.py')).read().split('c2 = 0.02')[0]
exec(src)
alpha = 1e-7; Om_dm = 0.1201075/0.6732117**2
lines = ['chi2(ref) = %.3f' % chi2(ref)]
for Y in [float(x) for x in os.environ.get("AV2_Y", "1e-3,1e-2,1e-1").split(",")]:
    M2 = 3*Y*Om_dm*H0**2/(alpha*(1-Y))
    for tag, m2 in [(f'GKR_Y{Y:g}', M2), (f'GKR_Y{Y:g}_sansmasse', 0.0)]:
        o = compare(run(tag, dict(LVDM_Y=Y, LVDM_CCHI2=1.0/(1-2*alpha), LVDM_BOA=0.0, LVDM_B=3.0, LVDM_M2=m2)), ref)
        lines.append(tag+f'  (M2/H0^2={m2/H0**2:.3g})  '+'  '.join(f'{k}={v:.3e}' for k, v in o.items()))
        print(lines[-1], flush=True)
open(os.path.join(here, os.environ.get('AV2_OUT', 'e931_resultats_av2.txt')), 'w').write('\n'.join(lines)+'\n')
