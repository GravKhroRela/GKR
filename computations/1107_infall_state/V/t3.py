import sys, time; sys.path.insert(0, "/home/claude/gkr/dossier_1107/V")
from q3 import *
t=time.time(); b = Ball(iso(16.5,0.221,), 200**2/76, 76*16.5/(np.sqrt(2)*200)); u=np.ones((b.Nr,b.Nm))
f,uu=b.minimise(u); print(time.time()-t, f/b.Egrad_scale(), b.wmean(uu), b.energy(u.ravel())[0]/b.Egrad_scale())
for s in (1e2,1e3,1e4):
    b.s=s; t=time.time(); f,uu=b.minimise(u); print(s, time.time()-t, b.wmean(uu))
