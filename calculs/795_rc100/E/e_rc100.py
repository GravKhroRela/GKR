import sys, numpy as np
from scipy.optimize import brentq
d = np.genfromtxt(sys.argv[1], delimiter=',', names=True, dtype=None, encoding='utf-8')
print("lignes:", len(d))
for k in ('Re','Vc','efDM'):
    print(k, "min", d[k].min(), "nb <= 0 :", int((d[k] <= 0).sum()))
print("fDM hors ]0,1[ :", [(int(i), float(f)) for i, f in zip(d['id'], d['fDM']) if not (0 < f < 1)])
a0 = 1.132e-10; B = 6*a0; kpc = 3.0857e19
D = lambda y: y*(np.sqrt(1+9*y*y) - 3*y)
g = lambda y: B*(2*y - D(y)); gN = lambda y: 2*B*(y - D(y))
gobs = (d['Vc']*1e3)**2/(d['Re']*kpc)
fS = np.array([1 - gN(y)/go for go in gobs for y in [brentq(lambda y: g(y)-go, 0, 1e6, xtol=1e-14, rtol=1e-14)]])
r = (d['fDM'] - fS)/d['efDM']
print("g_obs/a0 médiane : %.4f" % np.median(gobs/a0))
print("1 médiane f_S  : %.4f" % np.median(fS))
print("2 médiane fDM  : %.4f" % np.median(d['fDM']))
print("3 médiane r    : %.4f" % np.median(r))
print("4 chi2_nu      : %.4f" % (np.sum(r**2)/len(r)))
print("5 r>2 : %d ; r<-2 : %d" % ((r > 2).sum(), (r < -2).sum()))
