# information 809c-V : excluded groups, infinite Jeans bound, margins
import numpy as np
__file__='computations/809_depairing/V/calc_809_c.py'
src=open(__file__).read().split('# ---------------- criterion')[0]
exec(src)
for r in ctl:
    if not r['fig']:
        o=Obj(r['name'],'g',r['MD'],r['c'],r['RD'],r['RD']); print('exclu',r['name'],'min sigJ [10,rD] = %.1f'%minsig(o)[0])
o=[x for x in GR if x.name=='NGC2563'][0]
s100=o.sig(10.0)[0]; o.rout=1e4*o.RD; sinf=o.sig(10.0)[0]; print('NGC2563 sig(10): 100 r_D %.3f ; 1e4 r_D %.3f'%(s100,sinf))
print('max sigma_S = %.2f ; margin log10(sigma*_F/max sigma_S) = %.4f dex'%(sS.max(),np.log10(254.96/sS.max())))
print('sigma_S Vflat>0 only : max %.2f'%max(g['sig'] for g in GAL if g['src']=='Vflat'))
print('sigma_S max(Vobs)/sqrt2 : max %.2f'%max(g['sig'] for g in GAL if g['src']!='Vflat'))
