import csv, numpy as np, sys
tag = sys.argv[1]
P = {r['name']: r for r in csv.DictReader(open(f"e1118_P_{tag}.csv"))}
B = {r['name']: r for r in csv.DictReader(open("e1118_fits.csv"))}
names = sorted(set(P) & set(B))
f = lambda D, k: np.array([float(D[n][k]) for n in names])
N = f(P, 'N'); Mb = f(P, 'Mb'); sB = f(P, 'sB'); s2 = f(P, 'sP2')
c = dict(L=f(B, 'chi_L'), I1=f(B, 'chi_I1'), I2=f(B, 'chi_I2'), NFW=f(B, 'chi_N'), P1=f(P, 'chi_P1'), P2=f(P, 'chi_P2'))
k = dict(L=0, I1=1, I2=2, NFW=2, P1=1, P2=2)
print(f"== {tag}  n={len(names)}")
for m in c: print(f"  {m}: median chi2_nu = {np.median(c[m]/np.maximum(N-k[m],1)):.2f}")
bic = {m: c[m] + k[m]*np.log(N) for m in c}
for a, b in (('P1','L'), ('P2','L'), ('P1','P2'), ('P2','I2'), ('P1','I1')):
    d = bic[a]-bic[b]
    print(f"  dBIC {a}-{b}: sum={d.sum():.0f}  {a} better(<-6)={np.sum(d<-6)}  {b} better(>6)={np.sum(d>6)}")
x = np.log10(s2/sB)
A = np.vstack([np.ones(len(Mb)), np.log10(Mb)]).T
co = np.linalg.lstsq(A, np.log10(s2), rcond=None)[0]
print(f"  log(sP2/sBTF): median={np.median(x):+.3f}, std={np.std(x):.3f}, MAD*1.48={1.4826*np.median(np.abs(x-np.median(x))):.3f}, 16-84%={np.percentile(x,[16,84]).round(3)}")
print(f"  slope log sigma vs log Mb = {co[1]:.3f}")
dchi = c['P1']-c['P2']
print(f"  galaxies compatible with sigma_BTF (dchi2<4): {np.sum(dchi<4)}/{len(names)}")
for lo,hi in ((7,9),(9,10),(10,10.7),(10.7,12)):
    m = (np.log10(Mb)>=lo)&(np.log10(Mb)<hi)
    print(f"   logMb {lo}-{hi}: n={m.sum()} median log(s2/sB)={np.median(x[m]):+.3f} std={np.std(x[m]):.3f} frac compat={np.mean(dchi[m]<4):.2f}")
