# V indépendant : Monte Carlo direct de la fonction de masse des amas (et non la formule de Poisson)
import numpy as np
rng=np.random.default_rng(12345)
Mlo,Mhi=1e2,1e7
def tirage(n):   # dN/dM ~ M^-2 : inverse de la CDF
    u=rng.random(n); return 1/(1/Mlo-u*(1/Mlo-1/Mhi))
meanM=np.log(Mhi/Mlo)/(1/Mlo-1/Mhi)   # masse moyenne d'un amas
def P_MC(Ms,G,ntr=4000):
    Mtot=G*Ms; lam=Mtot/meanM          # nombre moyen d'amas (Poisson)
    if lam>2e5:  return 1.0
    k=0; 
    for _ in range(ntr):
        n=rng.poisson(lam)
        if n and tirage(n).max()>=1e5: k+=1
    return k/ntr
L=[l.split() for l in open('donnees/sparc/SPARC_Lelli2016c.mrt').read().splitlines()[98:] if len(l.split())>=18]
for G in (0.05,0.1,0.2):
    ps=[P_MC(0.5e9*float(t[7]),G,1000) for t in L]
    print(f"SPARC Gamma={G}: fraction attendue nee souple = {np.mean(ps):.3f} (n={len(ps)})")
# naines classiques : M* de McConnachie 2012 (source differente de Read 2019 utilisee par E)
dw={'Draco':2.9e5,'UMi':2.9e5,'Sextans':4.4e5,'LeoII':7.4e5,'Carina':3.8e5,'Sculptor':2.3e6,'LeoI':5.5e6,'Fornax':2.0e7}
print('Naines (Gamma=0.1, M* McConnachie 2012):',' '.join(f"{k} {P_MC(v,0.1):.2f}" for k,v in dw.items()))
print('Fornax avec M*=4.3e7 (Read 2019):',P_MC(4.3e7,0.1))
