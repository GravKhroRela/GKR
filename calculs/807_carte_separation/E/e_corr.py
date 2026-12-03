import json; d=json.load(open('e_res.json')); cl=d['cl']
for G_ in ('1','2'):
    n=sum(not any(g['gb'+G_]<=c['gb'] and g['pc'+G_]>=c['pc'] for c in cl) for g in d['gal'])
    print("S1 corrige G%s : %d"%(G_,n))
n=sum(not any(g['gb1']<=c['gb'] and g['pcC2']>=c['pc'] for c in cl) for g in d['gal']); print("C2 corrige",n)
