# information : NFW Jeans sigma vs adopted sigma (groups at R_proj, 5 kpc ; clusters at 5 kpc, R500 ; galaxies at R_last)
import runpy,os,numpy as np
ns=runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)),'calc_809_b.py'),run_name='x')
km=1e3
for o in ns['GR']: print('%-9s sig_obs %4.0f  sigJ(5kpc) %5.0f  sigJ(Rproj) %5.0f'%(o['name'],o['sig'],o['H'].sigJ(5.0)/km,o['H'].sigJ(o['rmax'])/km))
for o in ns['CL']: print('%-9s sig %4.0f  sigJ(5kpc) %5.0f  sigJ(R500) %5.0f'%(o['name'],o['sig'],o['H'].sigJ(5.0)/km,o['H'].sigJ(o['rmax'])/km))
r=np.array([g['sJ']/g['sig'] for g in ns['GAL']]); print('galaxies sigJ(R_last)/(Vmax/sqrt2) min/med/max',r.min(),np.median(r),r.max())
