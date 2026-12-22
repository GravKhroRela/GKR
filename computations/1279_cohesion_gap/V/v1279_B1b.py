import sys,json; sys.path.insert(0,'/home/claude/dossiers/1279_cohesion_gap/V')
from v1279_B1 import *
def cond(bP,sT,**k): 
    a=solve(bP,sT,**k); return a['rho'].max()/a['rs']-1
def bis(f,a,b,tol):
    fa=f(a)>0
    while b-a>tol:
        c=.5*(a+b)
        if (f(c)>0)==fa: a=c
        else: b=c
    return .5*(a+b)
print('Seuil s_T (km/s) ; condensat si s_T < seuil')
for bP in (10.,20.):
    for kw in (dict(N=1500),dict(N=3000),dict(N=6000),dict(N=3000,rc=.5),dict(N=3000,kap=.03),dict(N=3000,kap=.3),dict(N=3000,kap=1.)):
        s=bis(lambda s:cond(bP,s,**kw),250,450,.002); a=solve(bP,s+.003,**kw); b=solve(bP,s-.05,**kw)
        print(bP,kw,'seuil %.3f'%s,'| juste au-dessus rho0/rs %.3f | 0,05 km/s sous: rho0/rs %.1f rc %.3f M %.3e'%(a['X0'],b['X0'],b['rc'],b['Mcore']),flush=True)
print('b_P frontiere a 311 km/s')
for N in (1500,3000,6000):
    f=bis(lambda b:cond(b,311.,N=N),8,25,.0005); print(N,'%.4f'%f)
print('coeur a 311 : b_P, rc, M(<rc), M au-dessus de saturation')
for bP in (5,8,10,12,14,15,16,17,17.5,18,18.5,20):
    v=[solve(bP,311.,N=N) for N in (3000,6000)]
    print(bP,*['rc %.4f M %.5e Mex %.4e rho0/rs %.1f q0/loi(rc/2)'%(a['rc'],a['Mcore'],a['Mex'],a['X0']) for a in v],flush=True)
# paroi : densite max est-elle au centre ? unicite : depart different
a=solve(10.,311.); b=solve(10.,311.,q0=(np.array([0,R]),np.array([0,G*Mc/R**2]))); c=solve(10.,311.,q0=(a['x'],np.sqrt(a['x']/R)*G*Mc/R**2)); print('unicite max|dq|',abs(b['q']-a['q']).max(),abs(c['q']-a['q']).max())
print('min rho/rs (loin)',(a['rho']/a['rs']).min(),'q(R)',a['q'][-1],'loi au bord sqrt(a0 gb)',np.sqrt(A0*a['gb'][-1]))
