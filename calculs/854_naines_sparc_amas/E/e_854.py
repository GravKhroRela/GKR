# Dossier 854 -- E. python3 -I -B e_854.py > e_854_sortie.txt
import numpy as np
L = []
lines = open('donnees/sparc/SPARC_Lelli2016c.mrt').read().splitlines()
for l in lines[98:]:
    t = l.split()
    if len(t) >= 18:
        try: L.append((t[0], float(t[7]), int(t[17])))
        except ValueError: pass
names = [x[0] for x in L]; Ms = np.array([0.5 * x[1] * 1e9 for x in L]); Q = np.array([x[2] for x in L])
print(f'SPARC : {len(Ms)} galaxies ; log M* : min {np.log10(Ms.min()):.2f} mediane {np.log10(np.median(Ms)):.2f}')
PA = lambda M: 1 / (1 + np.exp(-0.92 * (np.log10(M) - 7.0)))
def PB(M, Gam=0.1): N = Gam * M * (1e-5 - 1e-7) / np.log(1e5); return 1 - np.exp(-N)
for Gam in (0.05, 0.1, 0.2):
    pb = PB(Ms, Gam); print(f'B (Gamma = {Gam}) : fraction attendue nee souple = {pb.mean():.3f} ; Q<3 : {pb[Q<3].mean():.3f} ; galaxies avec P < 0,5 : {(pb<0.5).sum()}')
print(f'A (occupation actuelle, borne basse) : {PA(Ms).mean():.3f}')
print('Galaxies SPARC les plus faibles (B, Gamma = 0,1) :')
for i in np.argsort(Ms)[:12]: print(f'  {names[i]:10s} M* = {Ms[i]:.2e} ; P_B = {PB(Ms[i]):.2f} ; P_A = {PA(Ms[i]):.2f}')
print('Naines classiques (Read et al. 2019, M* en 1e6) :')
for n, m in (('Draco', 0.29), ('UMi', 0.29), ('Sextans', 0.44), ('LeoII', 0.74), ('Carina', 0.38), ('Sculptor', 2.3), ('LeoI', 5.5), ('Fornax', 43)):
    print(f'  {n:9s} P_B(0,1) = {PB(m*1e6):.2f} ; P_B(0,2) = {PB(m*1e6, 0.2):.2f} ; P_A = {PA(m*1e6):.2f}')
