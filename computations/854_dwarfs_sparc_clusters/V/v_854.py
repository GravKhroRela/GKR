# independent V : direct Monte Carlo of the cluster mass function (not the Poisson formula)
import numpy as np
rng=np.random.default_rng(12345)
Mlo,Mhi=1e2,1e7
def tirage(n):   # dN/dM ~ M^-2 : inverse of the CDF
    u=rng.random(n); return 1/(1/Mlo-u*(1/Mlo-1/Mhi))
meanM=np.log(Mhi/Mlo)/(1/Mlo-1/Mhi)   # mean mass of a cluster
def P_MC(Ms,G,ntr=4000):
    Mtot=G*Ms; lam=Mtot/meanM          # mean number of clusters (Poisson)
    if lam>2e5:  return 1.0
    k=0; 
    for _ in range(ntr):
        n=rng.poisson(lam)
        if n and tirage(n).max()>=1e5: k+=1
    return k/ntr
L=[l.split() for l in open('data/sparc/SPARC_Lelli2016c.mrt').read().splitlines()[98:] if len(l.split())>=18]
for G in (0.05,0.1,0.2):
    ps=[P_MC(0.5e9*float(t[7]),G,1000) for t in L]
    print(f"SPARC Gamma={G}: expected fraction born soft = {np.mean(ps):.3f} (n={len(ps)})")
# classical dwarfs : M* from McConnachie 2012 (a source different from Read 2019 used by E)
dw={'Draco':2.9e5,'UMi':2.9e5,'Sextans':4.4e5,'LeoII':7.4e5,'Carina':3.8e5,'Sculptor':2.3e6,'LeoI':5.5e6,'Fornax':2.0e7}
print('Dwarfs (Gamma=0.1, M* McConnachie 2012):',' '.join(f"{k} {P_MC(v,0.1):.2f}" for k,v in dw.items()))
print('Fornax with M*=4.3e7 (Read 2019):',P_MC(4.3e7,0.1))
