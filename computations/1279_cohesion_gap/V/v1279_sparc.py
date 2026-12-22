# V 1279 : bibliotheque SPARC commune (donnees, grilles, appel du solveur C)
import numpy as np, ctypes as ct, json, os, time
V='/home/claude/dossiers/1279_cohesion_gap/V/'; S='/home/claude/gkr/data/sparc/'
A0=1.132e-10*3.0856775814913673e19/1e6   # (km/s)^2/kpc
G=4.30091e-6
L=ct.CDLL(V+'v1279_fit.so'); dp=ct.POINTER(ct.c_double); ip=ct.POINTER(ct.c_int)
L.fit.restype=ct.c_double; L.law_q.restype=ct.c_double; L.law_q.argtypes=[ct.c_double]
D=lambda a:a.ctypes.data_as(dp)
def galaxies(N=400):
    out=[]
    for l in open(S+'SPARC_Lelli2016c.mrt').read().split('\n')[98:]:
        f=l.split()
        if len(f)<18: continue
        name=f[0]; d,ed,inc,ei,Lu,MHI=map(float,(f[2],f[3],f[5],f[6],f[7],f[13])); Q=int(f[17])
        if Q>2 or inc<30: continue
        a=np.loadtxt(S+'rotmod/'+name+'_rotmod.dat',ndmin=2)
        r,Vo,eV,Vg,Vd,Vb=a[:,:6].T
        gg=Vg*abs(Vg)/r/A0; gs=(Vd*abs(Vd)+1.4*Vb*abs(Vb))/r/A0
        R=2*r[-1]; rc=max(.5*r[0],R/200); t=np.linspace(0,np.arcsinh(R/rc),N+1); x=rc*np.sinh(t); x[-1]=R
        def ext(y):
            z=np.interp(x,np.r_[0,r],np.r_[0,y]); k=x>r[-1]; z[k]=y[-1]*(r[-1]/x[k])**2; return z
        j=np.clip(np.searchsorted(x,r)-1,0,N-1).astype(np.int32); w=(r-x[j])/(x[j+1]-x[j])
        out.append(dict(name=name,n=len(r),N=N,x=x,Gg=ext(gg),Gs=ext(gs),j=j,w=w,r=r.copy(),Vo=Vo.copy(),eV=eV.copy(),bg=gg,bs=np.r_[A0/3493.0,gs],
            sD=ed/d,inc=inc,ei=ei,Mb=(0.5*Lu+1.33*MHI)*1e9))
    return out
def fit(g,m,kap=0.,fk=0,th=None):
    t=np.array([0,1,g['inc'],0.] if th is None else th,float); cd=ct.c_double(); ns=ct.c_long()
    c=L.fit(m,g['N'],g['n'],D(g['x']),D(g['Gg']),D(g['Gs']),g['j'].ctypes.data_as(ip),D(g['w']),D(g['r']),D(g['Vo']),D(g['eV']),D(g['bg']),D(g['bs']),
        ct.c_double(g['sD']),ct.c_double(g['inc']),ct.c_double(g['ei']),ct.c_double(kap),fk,D(t),ct.byref(cd),ct.byref(ns))
    return c,t,cd.value,ns.value
def solve(x,gb,m,kap,init=1.):
    q=np.zeros(len(x)); E=ct.c_double(); res=ct.c_double()
    rc=L.solve(m,len(x)-1,D(x),D(gb),ct.c_double(kap),ct.c_double(init),D(q),ct.byref(E),ct.byref(res))
    return q,rc,E.value,res.value
